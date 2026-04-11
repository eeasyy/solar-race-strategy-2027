#!/usr/bin/env python3
"""
텔레메트리 CSV에서 등속 구간을 추출하고, SteadyState.m / cdcrrestimator_final.m 과 동일한
물리·통계 파이프라인으로 저항력을 v^2에 대해 선형 회귀하여 CdA·Crr을 추정합니다.

  F = P_motor * eta / v  ≈  (0.5 * rho * CdA) * v^2 + Crr * m * g

회귀: Y = beta1 * v^2 + beta2  →  CdA = 2*beta1/rho,  Crr = beta2/(m*g)
MATLAB cdcrrestimator_final.m 은 frontal_area로 나눠 Cd만 출력합니다 (--frontal-area 사용 시 동일).

한계: 경사·바람은 여전히 편향을 만듭니다. 개선 옵션: 이상기체 rho(--air-temp-c + 기압),
ChallengerStrategy.m 식 가변 모터 효율(기본 켜짐, --no-dynamic-eta 로 끔), 구간 파워 CV 필터,
속도 빈 가중 Huber/OLS, 부트스트랩. MATLAB 파이프라인에 가깝게: --legacy.
"""

from __future__ import annotations

import argparse
import glob
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable, Optional

import numpy as np
import pandas as pd

# 기본 열 이름 (LOG_full.csv 헤더와 일치)
COL_SPEED = "Speed (km/h)"
COL_POWER = "Motor Power In (W)"
COL_TIME = "Timestamp"


COL_BRAKE = "Brake"
COL_GEAR = "Gear"
COL_THROTTLE = "Throttle Position (%)"
COL_MOTOR_RPM = "Motor RPM"

# 건조 공기 특정 기체상수 (J/(kg·K))
R_AIR = 287.05


@dataclass
class SteadyExtractParams:
    """SteadyState.m 기본 + 텔레메트리 기반 품질 필터(브레이크/기어/가속도)"""
    min_speed_kmh: float = 30.0
    min_power_w: float = 50.0
    window_size: int = 30
    speed_tolerance: float = 0.5
    power_tolerance: float = 400.0
    max_v_delta_kmh: float = 0.3
    min_duration_s: float = 20.0
    dt_nominal_s: float = 0.5
    # 행 단위: 브레이크 OFF, 주행 기어(NEUTRAL 제외)
    filter_brake_off: bool = True
    filter_gear_not_neutral: bool = True
    # 구간 단위: 평균 |dv/dt| (km/h/s) — 경사·가속 잔여를 줄임. None 이면 검사 안 함
    max_mean_abs_accel_kmh_s: float | None = 0.12
    # 구간 전체 속도 표준편차 (km/h). None 이면 검사 안 함
    max_segment_speed_std_kmh: float | None = 0.45
    max_throttle_pct: float | None = None  # 예: 90 — 급가속 구간 제외
    min_throttle_pct: float | None = None
    # 구간 전체 모터 파워 변동계수 std/mean (무차원). None 이면 미사용
    max_power_cv: float | None = 0.38


@dataclass
class PhysicalParams:
    """cdcrrestimator_final.m 과 맞춘 기본값"""
    air_density: float = 1.18
    gravity: float = 9.81
    mass_kg: float = 240.0
    eta_drivetrain: float = 0.97
    frontal_area_m2: Optional[float] = 1.0  # None 이면 Cd만 계산 안 함, CdA만 사용


def _median_dt_seconds(ts: pd.Series) -> float:
    t = pd.to_datetime(ts, errors="coerce")
    d = t.diff().dt.total_seconds().dropna()
    d = d[(d > 0) & (d < 10)]
    if d.empty:
        return 0.5
    return float(d.median())


def _series_upper_str(s: pd.Series) -> pd.Series:
    return s.astype(str).str.strip().str.upper()


def _telemetry_row_quality_mask(df: pd.DataFrame, p: SteadyExtractParams) -> pd.Series:
    """브레이크/기어/스로틀(옵션) — 열이 없으면 해당 조건은 생략."""
    n = len(df)
    ok = pd.Series(True, index=df.index)
    if p.filter_brake_off and COL_BRAKE in df.columns:
        b = _series_upper_str(df[COL_BRAKE])
        ok &= ~b.isin(["ON", "1", "TRUE", "YES"])
    if p.filter_gear_not_neutral and COL_GEAR in df.columns:
        g = _series_upper_str(df[COL_GEAR])
        ok &= ~g.isin(["NEUTRAL", "N", ""])
    if p.max_throttle_pct is not None and COL_THROTTLE in df.columns:
        th = pd.to_numeric(df[COL_THROTTLE], errors="coerce")
        ok &= th <= p.max_throttle_pct
    if p.min_throttle_pct is not None and COL_THROTTLE in df.columns:
        th = pd.to_numeric(df[COL_THROTTLE], errors="coerce")
        ok &= th >= p.min_throttle_pct
    return ok.fillna(False)


def segment_mean_abs_accel_kmh_s(sub: pd.DataFrame, dt_fallback_s: float) -> float:
    """구간 내 |dv/dt| 평균 (km/h per second)."""
    v = pd.to_numeric(sub[COL_SPEED], errors="coerce").to_numpy(dtype=float)
    if len(v) < 2:
        return 0.0
    if COL_TIME in sub.columns:
        t = pd.to_datetime(sub[COL_TIME], errors="coerce")
        if t.notna().sum() >= 2:
            secs = t.to_numpy(dtype="datetime64[ns]").astype("int64").astype(float) / 1e9
            dt = np.diff(secs)
            dv = np.diff(v)
            m = np.isfinite(dt) & (dt > 1e-4) & np.isfinite(dv)
            if m.any():
                return float(np.mean(np.abs(dv[m] / dt[m])))
    dt = dt_fallback_s
    dv = np.diff(v)
    m = np.isfinite(dv)
    if not m.any():
        return 0.0
    return float(np.mean(np.abs(dv[m] / dt)))


def segment_speed_std_kmh(sub: pd.DataFrame) -> float:
    v = pd.to_numeric(sub[COL_SPEED], errors="coerce")
    return float(np.nanstd(v.to_numpy(), ddof=0))


def segment_power_cv(sub: pd.DataFrame) -> float:
    """모터 파워 std/|mean|. 평균이 0에 가까우면 큰 값 반환."""
    p = pd.to_numeric(sub[COL_POWER], errors="coerce").to_numpy(dtype=float)
    m = float(np.nanmean(p))
    s = float(np.nanstd(p, ddof=0))
    if not np.isfinite(m) or abs(m) < 1.0:
        return float("inf")
    return s / abs(m)


def air_density_from_pressure_temp(pressure_pa: float, temp_c: float) -> float:
    """이상기체 근사: rho = p / (R * T_K). 습도 미보정."""
    tk = temp_c + 273.15
    if tk <= 0:
        raise ValueError("온도(K)가 비정상입니다.")
    return float(pressure_pa / (R_AIR * tk))


def rpm_from_ground_speed_m_s(v_ms: float) -> float:
    """ChallengerStrategy.m motorPower 와 동일한 RPM–속도 관계 (m/s 입력)."""
    return float((v_ms * 3.6) / (0.62 * np.pi * 60.0 / 1000.0))


def motor_efficiency_electrical_to_mechanical(
    p_elec_w: float,
    rpm: float,
    *,
    max_iter: int = 40,
    tol_w: float = 0.5,
) -> float:
    """
    ChallengerStrategy.m: P_mech = P_elec * effm, effm = (w/(w+0.1765*(Pm/w)))*0.985
    고정점으로 effm 수렴. 비정상 입력 시 보수적 0.92 반환.
    """
    if p_elec_w <= 1.0 or not np.isfinite(rpm) or rpm < 1.0:
        return 0.92
    w = (2.0 * np.pi / 60.0) * rpm
    if w < 1e-6:
        return 0.985
    pm = p_elec_w * 0.88
    effm = 0.9
    for _ in range(max_iter):
        t = pm / w
        effm = (w / (w + 0.1765 * t)) * 0.985
        effm = float(np.clip(effm, 0.2, 0.995))
        pm_new = p_elec_w * effm
        if abs(pm_new - pm) < tol_w:
            return effm
        pm = pm_new
    return float(np.clip(effm, 0.2, 0.995))


def huber_linear_fit(
    x: np.ndarray,
    y: np.ndarray,
    *,
    max_iter: int = 50,
    tol: float = 1e-6,
    k: float = 1.345,
) -> tuple[np.ndarray, np.ndarray]:
    """
    Y = beta0*x + beta1 (단, 우리는 X = [x, 1]) 형태의 Huber IRLS.
    x: (n,), y: (n,) — 설계행렬 [x, ones] 에 대해 2계수 반환.
    """
    X = np.column_stack([x.astype(float), np.ones(len(x))])
    n, _ = X.shape
    beta = np.linalg.lstsq(X, y.astype(float), rcond=None)[0]
    for _ in range(max_iter):
        r = y - X @ beta
        mad = np.median(np.abs(r - np.median(r)))
        scale = 1.4826 * mad if mad > 1e-12 else np.std(r)
        if scale < 1e-12:
            break
        u = np.abs(r / (k * scale))
        w = np.where(u <= 1.0, 1.0, (k * scale) / (np.abs(r) + 1e-12))
        W = np.sqrt(w)
        Xw = X * W[:, None]
        yw = y * W
        beta_new = np.linalg.lstsq(Xw, yw, rcond=None)[0]
        if np.max(np.abs(beta_new - beta)) < tol:
            beta = beta_new
            break
        beta = beta_new
    return beta, r


def weighted_lstsq_2d(x: np.ndarray, y: np.ndarray, sw: np.ndarray) -> np.ndarray:
    """min ||diag(sw) @ (X@beta - y)|| ; sw = sqrt(weight) per row."""
    X = np.column_stack([x.astype(float), np.ones(len(x))])
    Xw = X * sw[:, None]
    yw = y.astype(float) * sw
    beta, _, _, _ = np.linalg.lstsq(Xw, yw, rcond=None)
    return beta


def huber_linear_fit_weighted(
    x: np.ndarray,
    y: np.ndarray,
    sw: np.ndarray,
    *,
    max_iter: int = 50,
    tol: float = 1e-6,
    k: float = 1.345,
) -> np.ndarray:
    """가중 Huber IRLS. sw = sqrt(weight)."""
    X = np.column_stack([x.astype(float), np.ones(len(x))])
    beta = weighted_lstsq_2d(x, y, sw)
    y = y.astype(float)
    for _ in range(max_iter):
        r = y - X @ beta
        mad = np.median(np.abs(r - np.median(r)))
        scale = 1.4826 * mad if mad > 1e-12 else float(np.std(r))
        if scale < 1e-12:
            break
        u = np.abs(r / (k * scale))
        w_h = np.where(u <= 1.0, 1.0, (k * scale) / (np.abs(r) + 1e-12))
        sw_eff = sw * np.sqrt(w_h)
        beta_new = weighted_lstsq_2d(x, y, sw_eff)
        if np.max(np.abs(beta_new - beta)) < tol:
            beta = beta_new
            break
        beta = beta_new
    return beta


def load_telemetry_csv(path: str | Path) -> pd.DataFrame:
    path = Path(path)
    df = pd.read_csv(path, low_memory=False)
    if COL_SPEED not in df.columns or COL_POWER not in df.columns:
        raise KeyError(
            f"{path}: '{COL_SPEED}', '{COL_POWER}' 열이 필요합니다. "
            f"가능한 열: {list(df.columns)[:20]}..."
        )
    df[COL_SPEED] = pd.to_numeric(df[COL_SPEED], errors="coerce")
    df[COL_POWER] = pd.to_numeric(df[COL_POWER], errors="coerce")
    return df


def extract_steady_segments(
    df: pd.DataFrame,
    p: SteadyExtractParams | None = None,
) -> tuple[list[pd.DataFrame], float]:
    """
    SteadyState.m 과 동일한 마스크·구간 분할.
    반환: (구간별 서브프레임 리스트, 사용한 dt 초 단위 추정값)
    """
    p = p or SteadyExtractParams()
    if COL_TIME in df.columns:
        dt = _median_dt_seconds(df[COL_TIME])
    else:
        dt = p.dt_nominal_s

    min_rows = max(int(round(p.min_duration_s / dt)), 1)

    speed = df[COL_SPEED].to_numpy(dtype=float)
    power = df[COL_POWER].to_numpy(dtype=float)

    s = pd.Series(speed)
    pw = pd.Series(power)
    w = p.window_size
    s_std = s.rolling(window=w, min_periods=w).std()
    p_std = pw.rolling(window=w, min_periods=w).std()

    row_ok = _telemetry_row_quality_mask(df, p)
    mask_base = (s >= p.min_speed_kmh) & (pw >= p.min_power_w) & row_ok
    mask_steady = (s_std < p.speed_tolerance) & (p_std < p.power_tolerance)
    target = (mask_base & mask_steady).fillna(False).to_numpy()

    padded = np.concatenate([[False], target, [False]])
    diff = np.diff(padded.astype(np.int8))
    starts = np.where(diff == 1)[0]
    ends = np.where(diff == -1)[0] - 1

    segments: list[pd.DataFrame] = []
    for a, b in zip(starts, ends):
        n = b - a + 1
        if n < min_rows:
            continue
        v_start = speed[a]
        v_end = speed[b]
        if not (np.isfinite(v_start) and np.isfinite(v_end)):
            continue
        if abs(v_start - v_end) > p.max_v_delta_kmh:
            continue
        sub = df.iloc[a : b + 1].copy()
        if p.max_mean_abs_accel_kmh_s is not None:
            ma = segment_mean_abs_accel_kmh_s(sub, dt)
            if ma > p.max_mean_abs_accel_kmh_s:
                continue
        if p.max_segment_speed_std_kmh is not None:
            if segment_speed_std_kmh(sub) > p.max_segment_speed_std_kmh:
                continue
        if p.max_power_cv is not None:
            if segment_power_cv(sub) > p.max_power_cv:
                continue
        segments.append(sub)

    return segments, dt


def segment_summary(
    segments: Iterable[pd.DataFrame],
    phys: PhysicalParams,
    *,
    dynamic_eta: bool,
) -> pd.DataFrame:
    rows = []
    for i, sub in enumerate(segments):
        v = pd.to_numeric(sub[COL_SPEED], errors="coerce")
        pw = pd.to_numeric(sub[COL_POWER], errors="coerce")
        v_avg_kmh = float(np.nanmean(v))
        p_avg_w = float(np.nanmean(pw))
        v_ms = v_avg_kmh / 3.6

        if dynamic_eta and COL_MOTOR_RPM in sub.columns:
            rpm_s = pd.to_numeric(sub[COL_MOTOR_RPM], errors="coerce")
            rpm_avg = float(np.nanmean(rpm_s))
            if not np.isfinite(rpm_avg) or rpm_avg < 10.0:
                rpm_avg = rpm_from_ground_speed_m_s(v_ms)
            eff_m = motor_efficiency_electrical_to_mechanical(p_avg_w, rpm_avg)
            eta_eff = eff_m * phys.eta_drivetrain
        elif dynamic_eta:
            rpm_avg = rpm_from_ground_speed_m_s(v_ms)
            eff_m = motor_efficiency_electrical_to_mechanical(p_avg_w, rpm_avg)
            eta_eff = eff_m * phys.eta_drivetrain
        else:
            eta_eff = phys.eta_drivetrain

        rows.append(
            {
                "segment_id": i,
                "n_rows": len(sub),
                "v_avg_kmh": v_avg_kmh,
                "p_avg_w": p_avg_w,
                "eta_effective": float(np.clip(eta_eff, 0.05, 0.999)),
            }
        )
    return pd.DataFrame(rows)


def _build_binned_points(
    v_avg_kmh: np.ndarray,
    p_avg_w: np.ndarray,
    eta_segment: np.ndarray,
    phys: PhysicalParams,
    speed_bins: np.ndarray,
    min_points_per_bin: int,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """
    반환: x_arr, y_arr, bin_weights(세그먼트 개수), v_kmh_all, v_ms, y_all
    """
    v_ms = v_avg_kmh / 3.6
    valid = np.isfinite(v_ms) & np.isfinite(p_avg_w) & (v_ms > 0) & np.isfinite(eta_segment)
    v_avg_kmh = v_avg_kmh[valid]
    p_avg_w = p_avg_w[valid]
    eta_segment = eta_segment[valid]
    v_ms = v_ms[valid]
    y_all = (p_avg_w * eta_segment) / v_ms

    binned_x: list[float] = []
    binned_y: list[float] = []
    binned_w: list[float] = []

    for v_center in speed_bins:
        lo, hi = v_center - 2.5, v_center + 2.5
        m = (v_avg_kmh >= lo) & (v_avg_kmh < hi)
        n_bin = int(np.sum(m))
        if n_bin < min_points_per_bin:
            continue
        x_val = float(np.mean(v_ms[m] ** 2))
        y_val = float(np.median(y_all[m]))
        binned_x.append(x_val)
        binned_y.append(y_val)
        binned_w.append(float(np.sqrt(n_bin)))

    x_arr = np.array(binned_x, dtype=float)
    y_arr = np.array(binned_y, dtype=float)
    w_arr = np.array(binned_w, dtype=float)
    return x_arr, y_arr, w_arr, v_avg_kmh, v_ms, y_all


def binned_regression(
    v_avg_kmh: np.ndarray,
    p_avg_w: np.ndarray,
    eta_segment: np.ndarray,
    phys: PhysicalParams,
    speed_bins: np.ndarray | None = None,
    min_points_per_bin: int = 5,
    fit_method: str = "ols",
    use_bin_weights: bool = True,
) -> dict:
    """
    속도 빈별 median(Y), x = mean(v_ms^2). 빈 가중은 sqrt(세그먼트 수).
    fit_method: 'ols' | 'huber'
    """
    speed_bins = speed_bins if speed_bins is not None else np.arange(30, 95, 5, dtype=float)

    x_arr, y_arr, w_arr, v_avg_kmh, v_ms, y_all = _build_binned_points(
        v_avg_kmh, p_avg_w, eta_segment, phys, speed_bins, min_points_per_bin
    )

    if len(x_arr) < 2:
        raise ValueError(
            "빈당 최소 샘플 수를 만족하는 속도 대역이 부족합니다. "
            "로그가 짧거나 min_points_per_bin / 속도 범위를 조정하세요."
        )

    sw = w_arr if use_bin_weights else np.ones_like(w_arr)
    X = np.column_stack([x_arr, np.ones_like(x_arr)])
    if fit_method == "huber":
        beta_h = huber_linear_fit_weighted(x_arr, y_arr, sw)
        beta1, beta2 = float(beta_h[0]), float(beta_h[1])
        beta = np.array([beta1, beta2], dtype=float)
    else:
        beta = weighted_lstsq_2d(x_arr, y_arr, sw)
        beta1, beta2 = float(beta[0]), float(beta[1])

    y_pred = X @ beta
    ss_res = float(np.sum((y_arr - y_pred) ** 2))
    ss_tot = float(np.sum((y_arr - np.mean(y_arr)) ** 2))
    r_squared = 1.0 - (ss_res / ss_tot) if ss_tot > 0 else float("nan")

    cda = (2.0 * beta1) / phys.air_density
    crr = beta2 / (phys.mass_kg * phys.gravity)
    cd: Optional[float] = None
    if phys.frontal_area_m2 is not None and phys.frontal_area_m2 > 0:
        cd = cda / phys.frontal_area_m2

    return {
        "beta1_N_s2_m2": beta1,
        "beta2_N": beta2,
        "r_squared": r_squared,
        "cda_m2": cda,
        "crr": crr,
        "cd": cd,
        "binned_v2_m2_s2": x_arr,
        "binned_force_n": y_arr,
        "v2_all_m2_s2": v_ms**2,
        "y_all_n": y_all,
        "v_kmh_all": v_avg_kmh,
        "fit_method": fit_method,
        "use_bin_weights": use_bin_weights,
    }


def bootstrap_binned_regression(
    v_avg_kmh: np.ndarray,
    p_avg_w: np.ndarray,
    eta_segment: np.ndarray,
    phys: PhysicalParams,
    *,
    n_boot: int,
    speed_bins: np.ndarray | None = None,
    min_points_per_bin: int = 5,
    fit_method: str = "ols",
    use_bin_weights: bool = True,
    seed: int = 0,
) -> dict[str, np.ndarray]:
    """세그먼트 단위 리샘플 후 회귀 반복 → CdA, Crr 분포."""
    rng = np.random.default_rng(seed)
    n = len(v_avg_kmh)
    if n < 2:
        raise ValueError("부트스트랩에 세그먼트가 부족합니다.")
    speed_bins = speed_bins if speed_bins is not None else np.arange(30, 95, 5, dtype=float)
    cda_s: list[float] = []
    crr_s: list[float] = []
    r2_s: list[float] = []
    for _ in range(n_boot):
        idx = rng.integers(0, n, size=n)
        try:
            r = binned_regression(
                v_avg_kmh[idx],
                p_avg_w[idx],
                eta_segment[idx],
                phys,
                speed_bins=speed_bins,
                min_points_per_bin=min_points_per_bin,
                fit_method=fit_method,
                use_bin_weights=use_bin_weights,
            )
        except ValueError:
            continue
        cda_s.append(r["cda_m2"])
        crr_s.append(r["crr"])
        r2_s.append(r["r_squared"])
    if not cda_s:
        return {"cda_m2": np.array([]), "crr": np.array([]), "r_squared": np.array([])}
    return {
        "cda_m2": np.array(cda_s),
        "crr": np.array(crr_s),
        "r_squared": np.array(r2_s),
    }


def save_segments_csv(segments: list[pd.DataFrame], out_dir: Path, prefix: str = "SteadyState") -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    for i, sub in enumerate(segments):
        v = float(np.nanmean(pd.to_numeric(sub[COL_SPEED], errors="coerce")))
        n = len(sub)
        name = f"{prefix}_{i:03d}_{round(v):d}kmh_{n}rows.csv"
        sub.to_csv(out_dir / name, index=False)


def discover_csv_logs(paths: list[str]) -> list[Path]:
    files: list[Path] = []
    for raw in paths:
        p = Path(raw)
        if p.is_file() and p.suffix.lower() == ".csv":
            files.append(p)
        elif p.is_dir():
            files.extend(sorted(p.glob("*.csv")))
        else:
            expanded = sorted(glob.glob(raw))
            if not expanded:
                print(f"경고: 찾을 수 없음 — {raw}", file=sys.stderr)
            for e in expanded:
                pe = Path(e)
                if pe.is_file() and pe.suffix.lower() == ".csv":
                    files.append(pe)
    # de-dup
    seen = set()
    out: list[Path] = []
    for f in files:
        if f.resolve() not in seen:
            seen.add(f.resolve())
            out.append(f)
    return out


def main() -> int:
    parser = argparse.ArgumentParser(
        description="텔레메트리에서 등속 구간 추출 후 CdA·Crr 추정 (MATLAB SteadyState / cdcrrestimator 대응)"
    )
    parser.add_argument(
        "inputs",
        nargs="*",
        default=["."],
        help="CSV 파일, 디렉터리, 또는 glob (기본: 현재 디렉터리의 모든 CSV)",
    )
    parser.add_argument(
        "--log",
        dest="log_csv",
        default=None,
        help="단일 로그 파일 (지정 시 inputs 대신 이 파일만 분석)",
    )
    parser.add_argument(
        "--save-segments-dir",
        default=None,
        help="등속 구간을 SteadyState_*.csv 형태로 저장할 디렉터리",
    )
    parser.add_argument("--min-speed", type=float, default=30.0)
    parser.add_argument("--min-power", type=float, default=50.0)
    parser.add_argument("--window-size", type=int, default=30)
    parser.add_argument("--speed-tol", type=float, default=0.5)
    parser.add_argument("--power-tol", type=float, default=400.0)
    parser.add_argument("--max-v-delta", type=float, default=0.3)
    parser.add_argument("--min-duration", type=float, default=20.0)
    parser.add_argument("--rho", type=float, default=1.18, help="공기 밀도 (kg/m^3); 온도·기압 지정 시 무시")
    parser.add_argument(
        "--air-temp-c",
        type=float,
        default=None,
        metavar="C",
        help="기온(°C). --pressure-pa/--pressure-hpa 와 함께 쓰면 이상기체로 rho 계산",
    )
    parser.add_argument(
        "--pressure-pa",
        type=float,
        default=None,
        metavar="PA",
        help="기압(Pa). 기상대·센서 값",
    )
    parser.add_argument(
        "--pressure-hpa",
        type=float,
        default=None,
        metavar="HPA",
        help="기압(hPa). --pressure-pa 와 동시 사용 금지",
    )
    parser.add_argument("--mass", type=float, default=240.0, help="차량 질량 (kg)")
    parser.add_argument("--eta", type=float, default=0.97, help="구동계 효율")
    parser.add_argument(
        "--frontal-area",
        type=float,
        default=1.0,
        help="전면 면적 (m^2). 0 또는 음수면 Cd 계산 생략, CdA만 출력",
    )
    parser.add_argument("--min-per-bin", type=int, default=5)
    parser.add_argument(
        "--regression",
        choices=("ols", "huber"),
        default="huber",
        help="빈 요약점에 대한 회귀: ols=MATLAB과 동일, huber=이상치 완화(기본)",
    )
    parser.add_argument(
        "--bootstrap",
        type=int,
        default=0,
        metavar="N",
        help="세그먼트 단위 부트스트랩 횟수(0=안 함). 예: 400",
    )
    parser.add_argument("--bootstrap-seed", type=int, default=42)
    parser.add_argument(
        "--legacy",
        action="store_true",
        help="SteadyState.m+MATLAB과 가깝게: 브레이크/기어/가속도/구간표준편차 필터 끄고 OLS",
    )
    parser.add_argument(
        "--no-brake-filter",
        action="store_true",
        help="브레이크 ON 구간도 포함",
    )
    parser.add_argument(
        "--no-gear-filter",
        action="store_true",
        help="NEUTRAL 구간도 포함",
    )
    parser.add_argument(
        "--no-accel-filter",
        action="store_true",
        help="구간 평균 |dv/dt| 검사 끄기",
    )
    parser.add_argument(
        "--no-segment-std-filter",
        action="store_true",
        help="구간 속도 표준편차 상한 검사 끄기",
    )
    parser.add_argument(
        "--max-mean-abs-accel",
        type=float,
        default=None,
        help="구간 평균 |dv/dt| 상한 (km/h/s). 미지정 시 기본 0.12 (legacy/끄기 옵션 참고)",
    )
    parser.add_argument(
        "--max-segment-speed-std",
        type=float,
        default=None,
        help="구간 속도 표준편차 상한 (km/h). 미지정 시 기본 0.45",
    )
    parser.add_argument(
        "--max-throttle",
        type=float,
        default=None,
        metavar="PCT",
        help="스로틀 상한 %% (열 있을 때만). 급가속 의심 구간 제외",
    )
    parser.add_argument(
        "--no-dynamic-eta",
        action="store_true",
        help="모터 RPM·파워 기반 가변 효율 끄고 --eta 상수만 사용",
    )
    parser.add_argument(
        "--no-bin-weights",
        action="store_true",
        help="속도 빈 회귀 시 세그먼트 개수 가중치 끄기",
    )
    parser.add_argument(
        "--no-power-cv-filter",
        action="store_true",
        help="구간 모터 파워 변동계수(std/mean) 필터 끄기",
    )
    parser.add_argument(
        "--max-power-cv",
        type=float,
        default=None,
        help="구간 파워 CV 상한. 미지정 시 비-legacy 에서 0.38",
    )
    parser.add_argument("--plot", action="store_true", help="F vs v^2 플롯 표시")
    args = parser.parse_args()

    if args.pressure_pa is not None and args.pressure_hpa is not None:
        print("오류: --pressure-pa 와 --pressure-hpa 는 동시에 쓸 수 없습니다.", file=sys.stderr)
        return 2

    if args.legacy:
        use_accel = None
        use_seg_std = None
        use_power_cv = None
        filt_brake = False
        filt_gear = False
        reg_method = "ols"
        dynamic_eta = False
        legacy_bin_weights = False
    else:
        legacy_bin_weights = True
        filt_brake = not args.no_brake_filter
        filt_gear = not args.no_gear_filter
        reg_method = args.regression
        if args.no_accel_filter:
            use_accel = None
        else:
            use_accel = args.max_mean_abs_accel if args.max_mean_abs_accel is not None else 0.12
        if args.no_segment_std_filter:
            use_seg_std = None
        else:
            use_seg_std = args.max_segment_speed_std if args.max_segment_speed_std is not None else 0.45
        if args.no_power_cv_filter:
            use_power_cv = None
        else:
            use_power_cv = args.max_power_cv if args.max_power_cv is not None else 0.38
        dynamic_eta = not args.no_dynamic_eta

    ext_p = SteadyExtractParams(
        min_speed_kmh=args.min_speed,
        min_power_w=args.min_power,
        window_size=args.window_size,
        speed_tolerance=args.speed_tol,
        power_tolerance=args.power_tol,
        max_v_delta_kmh=args.max_v_delta,
        min_duration_s=args.min_duration,
        filter_brake_off=filt_brake,
        filter_gear_not_neutral=filt_gear,
        max_mean_abs_accel_kmh_s=use_accel,
        max_segment_speed_std_kmh=use_seg_std,
        max_throttle_pct=args.max_throttle,
        max_power_cv=use_power_cv,
    )
    fa = args.frontal_area
    rho_used = float(args.rho)
    if args.air_temp_c is not None:
        p_pa = args.pressure_pa
        if p_pa is None and args.pressure_hpa is not None:
            p_pa = float(args.pressure_hpa) * 100.0
        if p_pa is not None:
            rho_used = air_density_from_pressure_temp(float(p_pa), float(args.air_temp_c))
        else:
            print(
                "경고: --air-temp-c 만 지정됨. rho 는 --pressure-pa 또는 --pressure-hpa 가 필요합니다. --rho 사용.",
                file=sys.stderr,
            )
    phys = PhysicalParams(
        air_density=rho_used,
        mass_kg=args.mass,
        eta_drivetrain=args.eta,
        frontal_area_m2=None if fa <= 0 else fa,
    )
    use_bin_weights = (not args.no_bin_weights) and legacy_bin_weights

    if args.log_csv:
        log_files = [Path(args.log_csv)]
    else:
        log_files = discover_csv_logs(list(args.inputs))

    log_files = [f for f in log_files if not f.name.startswith("SteadyState_")]

    if not log_files:
        print("분석할 CSV 로그가 없습니다.", file=sys.stderr)
        return 1

    all_segments: list[pd.DataFrame] = []
    for lf in log_files:
        print(f"로드: {lf}")
        df = load_telemetry_csv(lf)
        segs, dt_used = extract_steady_segments(df, ext_p)
        print(f"  추정 샘플 간격 ≈ {dt_used:.3f} s, 등속 구간 {len(segs)}개")
        all_segments.extend(segs)

    if not all_segments:
        print("등속 구간이 없습니다. 필터(최소 속도/파워/지속시간)를 완화해 보세요.", file=sys.stderr)
        return 1

    if args.save_segments_dir:
        save_segments_csv(all_segments, Path(args.save_segments_dir))
        print(f"구간 CSV 저장: {args.save_segments_dir}")

    summ = segment_summary(all_segments, phys, dynamic_eta=dynamic_eta)
    print("\n구간 요약 (일부):")
    print(summ.head(10).to_string(index=False))
    if len(summ) > 10:
        print(f"  ... 총 {len(summ)}개 구간\n")

    vk = summ["v_avg_kmh"].to_numpy()
    pk = summ["p_avg_w"].to_numpy()
    eta_k = summ["eta_effective"].to_numpy()
    res = binned_regression(
        vk,
        pk,
        eta_k,
        phys,
        min_points_per_bin=args.min_per_bin,
        fit_method=reg_method,
        use_bin_weights=use_bin_weights,
    )

    print("========================================")
    print(f"  공기밀도 rho   : {phys.air_density:.4f} kg/m³")
    print(f"  가변 모터 η   : {'예 (Challenger식×구동계)' if dynamic_eta else '아니오 (상수 η)'}")
    print(f"  빈 가중       : {'예 (√세그먼트수)' if use_bin_weights else '아니오'}")
    print(f"  세그먼트 η 평균: {float(np.mean(eta_k)):.4f}")
    print(f"추정 결과 (빈 중앙값 + {res['fit_method'].upper()} 회귀)")
    print(f"  CdA           : {res['cda_m2']:.4f} m²")
    if res["cd"] is not None:
        print(f"  Cd (A={phys.frontal_area_m2} m²): {res['cd']:.4f}")
    print(f"  Crr           : {res['crr']:.5f}")
    print(f"  R²            : {res['r_squared']:.4f}")
    if res["beta2_N"] < 0:
        print("  경고: 굴러감 항(절편)이 음수입니다. 경사/바람/η 가정·필터를 점검하세요.")
    if args.bootstrap > 0:
        boot = bootstrap_binned_regression(
            vk,
            pk,
            eta_k,
            phys,
            n_boot=args.bootstrap,
            min_points_per_bin=args.min_per_bin,
            fit_method=reg_method,
            use_bin_weights=use_bin_weights,
            seed=args.bootstrap_seed,
        )
        if boot["cda_m2"].size > 0:
            def pct(a: np.ndarray, q: float) -> float:
                return float(np.percentile(a, q))

            print(
                f"  부트스트랩 {args.bootstrap}회 (유효 {len(boot['cda_m2'])}): "
                f"CdA [{pct(boot['cda_m2'], 2.5):.4f}, {pct(boot['cda_m2'], 97.5):.4f}] m², "
                f"Crr [{pct(boot['crr'], 2.5):.5f}, {pct(boot['crr'], 97.5):.5f}]"
            )
        else:
            print("  부트스트랩: 유효 샘플 없음(빈 조건을 완화해 보세요).")
    print("========================================")

    if args.plot:
        try:
            import matplotlib.pyplot as plt
        except ImportError:
            print("matplotlib 없음 — --plot 무시", file=sys.stderr)
            return 0

        v2 = res["v2_all_m2_s2"]
        y = res["y_all_n"]
        bx = res["binned_v2_m2_s2"]
        by = res["binned_force_n"]
        b1, b2 = res["beta1_N_s2_m2"], res["beta2_N"]
        x_line = np.linspace(float(np.min(bx)) * 0.8, float(np.max(bx)) * 1.2, 100)
        y_line = b1 * x_line + b2

        plt.figure(figsize=(8, 5))
        plt.scatter(v2, y, s=8, alpha=0.35, c="0.7", label="Raw segments")
        plt.scatter(bx, by, s=80, c="red", marker="o", label="Binned median")
        plt.plot(x_line, y_line, "b-", lw=2, label="Fit")
        plt.grid(True)
        plt.xlabel("v² (m²/s²)")
        plt.ylabel("F = P·η(v,P) / v  (N)")
        plt.title(
            f"Steady-state ({res['fit_method']})  R² = {res['r_squared']:.4f}"
        )
        plt.legend(loc="best")
        plt.tight_layout()
        plt.show()

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
