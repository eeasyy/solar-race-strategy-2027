#!/usr/bin/env python3
"""
텔레메트리 CSV에서 등속 구간을 추출하고, SteadyState.m / cdcrrestimator_final.m 과 동일한
물리·통계 파이프라인으로 저항력을 v^2에 대해 선형 회귀하여 CdA·Crr을 추정합니다.

  F = P_motor * eta / v  ≈  (0.5 * rho * CdA) * v^2 + Crr * m * g

회귀: Y = beta1 * v^2 + beta2  →  CdA = 2*beta1/rho,  Crr = beta2/(m*g)

[파이프라인 개선]
  Pass 1 : 수식 기반 eta로 초기 Cd/Crr 추정
  측정   : 초기 Cd/Crr로 실측 모터 효율 룩업테이블 생성
           배터리 Rint로 P_elec 전압강하 보정
           MPPT 실측 효율 확인
  Pass 2 : 실측 eta + 보정 P_elec으로 최종 Cd/Crr 재추정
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

COL_SPEED    = "Speed (km/h)"
COL_POWER    = "Power (W)"
COL_TIME     = "Timestamp"
COL_BRAKE    = "Brake"
COL_GEAR     = "GEAR"
COL_THROTTLE = "Throttle (%)"
COL_MOTOR_RPM = "RPM"
R_AIR = 287.05


# ─────────────────────────────────────────────
# 데이터클래스
# ─────────────────────────────────────────────

@dataclass
class SteadyExtractParams:
    min_speed_kmh: float = 30.0
    min_power_w: float = 50.0
    window_size: int = 30
    speed_tolerance: float = 0.5
    power_tolerance: float = 400.0
    max_v_delta_kmh: float = 0.3
    min_duration_s: float = 20.0
    dt_nominal_s: float = 0.5
    filter_brake_off: bool = True
    filter_gear_not_neutral: bool = True
    max_mean_abs_accel_kmh_s: float | None = 0.12
    max_segment_speed_std_kmh: float | None = 0.45
    max_throttle_pct: float | None = None
    min_throttle_pct: float | None = None
    max_power_cv: float | None = 0.38


@dataclass
class PhysicalParams:
    air_density: float = 1.18
    gravity: float = 9.81
    mass_kg: float = 240.0
    eta_drivetrain: float = 0.97
    frontal_area_m2: Optional[float] = 1.0


# ─────────────────────────────────────────────
# 유틸리티
# ─────────────────────────────────────────────

def _median_dt_seconds(ts: pd.Series) -> float:
    t = pd.to_datetime(ts, errors="coerce")
    d = t.diff().dt.total_seconds().dropna()
    d = d[(d > 0) & (d < 10)]
    return float(d.median()) if not d.empty else 0.5


def _series_upper_str(s: pd.Series) -> pd.Series:
    return s.astype(str).str.strip().str.upper()


def _telemetry_row_quality_mask(df: pd.DataFrame, p: SteadyExtractParams) -> pd.Series:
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
    dv = np.diff(v)
    m = np.isfinite(dv)
    return float(np.mean(np.abs(dv[m] / dt_fallback_s))) if m.any() else 0.0


def segment_speed_std_kmh(sub: pd.DataFrame) -> float:
    v = pd.to_numeric(sub[COL_SPEED], errors="coerce")
    return float(np.nanstd(v.to_numpy(), ddof=0))


def segment_power_cv(sub: pd.DataFrame) -> float:
    p = pd.to_numeric(sub[COL_POWER], errors="coerce").to_numpy(dtype=float)
    m = float(np.nanmean(p))
    s = float(np.nanstd(p, ddof=0))
    if not np.isfinite(m) or abs(m) < 1.0:
        return float("inf")
    return s / abs(m)


def air_density_from_pressure_temp(pressure_pa: float, temp_c: float) -> float:
    tk = temp_c + 273.15
    if tk <= 0:
        raise ValueError("온도(K)가 비정상입니다.")
    return float(pressure_pa / (R_AIR * tk))


def rpm_from_ground_speed_m_s(v_ms: float) -> float:
    return float((v_ms * 3.6) / (0.62 * np.pi * 60.0 / 1000.0))


def motor_efficiency_formula(p_elec_w: float, rpm: float,
                              max_iter: int = 40, tol_w: float = 0.5) -> float:
    """ChallengerStrategy.m 수식 기반 모터 효율 (Pass 1용)."""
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


# ─────────────────────────────────────────────
# CSV 로드
# ─────────────────────────────────────────────

def load_telemetry_csv(path: str | Path) -> pd.DataFrame:
    path = Path(path)
    df = None
    for enc in ['utf-8', 'cp949', 'utf-16', 'euc-kr', 'latin1']:
        try:
            df = pd.read_csv(path, low_memory=False, encoding=enc,
                             encoding_errors='replace')
            break
        except Exception:
            continue
    if df is None:
        raise ValueError(f"{path} 파일을 읽을 수 없습니다.")

    df.columns = [str(c).replace('\x00', '').strip() for c in df.columns]
    df = df.replace(to_replace=r'[\x00]', value='', regex=True)

    # 모터 전력 계산
    v_col = next((c for c in df.columns if 'Voltage_WS22' in c), None)
    i_col = next((c for c in df.columns if 'Current_WS22' in c), None)
    if v_col and i_col:
        df[v_col] = pd.to_numeric(df[v_col], errors='coerce')
        df[i_col] = pd.to_numeric(df[i_col], errors='coerce')
        df['Real_Motor_Power'] = df[v_col] * df[i_col]
    else:
        fallback = next((c for c in df.columns if 'Power' in c), COL_POWER)
        df['Real_Motor_Power'] = pd.to_numeric(df[fallback], errors='coerce')

    df[COL_POWER] = df['Real_Motor_Power']
    df[COL_SPEED] = pd.to_numeric(df[COL_SPEED], errors="coerce")

    # 숫자 변환 가능한 열 일괄 변환
    for col in df.columns:
        converted = pd.to_numeric(df[col], errors='coerce')
        if converted.notna().sum() > len(df) * 0.3:
            df[col] = converted

    return df


# ─────────────────────────────────────────────
# Step 1: MPPT 효율 측정
# ─────────────────────────────────────────────

def analyze_mppt_efficiency(df: pd.DataFrame) -> pd.DataFrame:
    """MPPT 채널별 실측 효율. 결과는 참고용 — Cd/Crr 회귀에 직접 영향 없음."""
    mppt_stats = {}
    for i in range(1, 4):
        in_col   = f'MPPT{i}_IN_W'
        out_col  = f'MPPT{i}_OUT_W'
        temp_col = f'MPPT{i}_MOSFET_TEMP'
        if in_col in df.columns and out_col in df.columns:
            df[in_col]  = pd.to_numeric(df[in_col],  errors='coerce')
            df[out_col] = pd.to_numeric(df[out_col], errors='coerce')
            valid = df[df[in_col] > 1.0].copy()
            valid['Efficiency'] = (valid[out_col] / valid[in_col]).clip(0, 1)
            if not valid.empty:
                mppt_stats[f'MPPT{i}'] = {
                    'Mean_Efficiency': valid['Efficiency'].mean(),
                    'Mean_Temp(C)': pd.to_numeric(
                        valid[temp_col], errors='coerce').mean()
                        if temp_col in df.columns else np.nan,
                    'Samples': len(valid)
                }
    return pd.DataFrame(mppt_stats).T


# ─────────────────────────────────────────────
# Step 2: 배터리 Rint 측정
# ─────────────────────────────────────────────

def estimate_battery_rint(df: pd.DataFrame) -> tuple[pd.DataFrame, float]:
    """
    SOC 구간별 Rint 추정.
    반환: (결과 DataFrame, 전체 평균 Rint)
    평균 Rint는 P_elec 보정에 사용됨.
    """
    soc_col  = next((c for c in df.columns if 'SOC' in c and '%' in c), None)
    volt_col = next((c for c in df.columns if 'BatteryVoltage' in c
                     or ('Voltage' in c and 'Battery' in c)), None)
    curr_col = next((c for c in df.columns if 'BatteryCurrent' in c
                     or ('Current' in c and 'Battery' in c)), None)

    if not (soc_col and volt_col and curr_col):
        print("  [Rint] 배터리 열을 찾지 못했습니다 → Rint 보정 생략")
        return pd.DataFrame(), 0.0

    df = df.copy()
    df[soc_col]  = pd.to_numeric(df[soc_col],  errors='coerce')
    df[volt_col] = pd.to_numeric(df[volt_col], errors='coerce')
    df[curr_col] = pd.to_numeric(df[curr_col], errors='coerce')
    df['SOC_round'] = df[soc_col].round()

    rin_results = []
    for soc, group in df.groupby('SOC_round'):
        clean = group[[curr_col, volt_col]].dropna()
        if len(clean) <= 10 or clean[curr_col].std() <= 0.1:
            continue
        I = clean[curr_col].to_numpy(dtype=float)
        V = clean[volt_col].to_numpy(dtype=float)
        mask = np.isfinite(I) & np.isfinite(V)
        I, V = I[mask], V[mask]
        if len(I) <= 2:
            continue
        try:
            slope, intercept = np.polyfit(I, V, 1)
        except np.linalg.LinAlgError:
            continue
        # 방전전류 부호 자동 감지
        r_int = slope if float(np.mean(I)) < 0 else -slope
        if r_int > 0:
            rin_results.append({
                'SOC (%)':     soc,
                'R_int(Ohms)': r_int,
                'V_oc_Est(V)': intercept,
                'Samples':     len(I)
            })

    result_df = pd.DataFrame(rin_results)
    mean_rint = float(result_df['R_int(Ohms)'].mean()) if not result_df.empty else 0.0
    return result_df, mean_rint


# ─────────────────────────────────────────────
# Step 3: 등속 구간 추출
# ─────────────────────────────────────────────

def extract_steady_segments(
    df: pd.DataFrame,
    p: SteadyExtractParams | None = None,
) -> tuple[list[pd.DataFrame], float]:
    p = p or SteadyExtractParams()
    dt = _median_dt_seconds(df[COL_TIME]) if COL_TIME in df.columns else p.dt_nominal_s
    min_rows = max(int(round(p.min_duration_s / dt)), 1)

    speed = df[COL_SPEED].to_numpy(dtype=float)
    power = df[COL_POWER].to_numpy(dtype=float)
    s  = pd.Series(speed)
    pw = pd.Series(power)
    w  = p.window_size
    s_std = s.rolling(window=w, min_periods=w).std()
    p_std = pw.rolling(window=w, min_periods=w).std()

    row_ok      = _telemetry_row_quality_mask(df, p)
    mask_base   = (s >= p.min_speed_kmh) & (pw >= p.min_power_w) & row_ok
    mask_steady = (s_std < p.speed_tolerance) & (p_std < p.power_tolerance)
    target = (mask_base & mask_steady).fillna(False).to_numpy()

    padded = np.concatenate([[False], target, [False]])
    diff   = np.diff(padded.astype(np.int8))
    starts = np.where(diff == 1)[0]
    ends   = np.where(diff == -1)[0] - 1

    segments: list[pd.DataFrame] = []
    for a, b in zip(starts, ends):
        n = b - a + 1
        if n < min_rows:
            continue
        v_start, v_end = speed[a], speed[b]
        if not (np.isfinite(v_start) and np.isfinite(v_end)):
            continue
        if abs(v_start - v_end) > p.max_v_delta_kmh:
            continue
        sub = df.iloc[a: b + 1].copy()
        if p.max_mean_abs_accel_kmh_s is not None:
            if segment_mean_abs_accel_kmh_s(sub, dt) > p.max_mean_abs_accel_kmh_s:
                continue
        if p.max_segment_speed_std_kmh is not None:
            if segment_speed_std_kmh(sub) > p.max_segment_speed_std_kmh:
                continue
        if p.max_power_cv is not None:
            if segment_power_cv(sub) > p.max_power_cv:
                continue
        segments.append(sub)

    return segments, dt


# ─────────────────────────────────────────────
# Step 4: 실측 모터 효율 룩업테이블
# ─────────────────────────────────────────────

def build_motor_eta_lookup(
    segments: list[pd.DataFrame],
    cda_m2: float,
    crr: float,
    phys: PhysicalParams,
    rint_ohm: float = 0.0,
    bin_size_kmh: float = 5.0,
) -> dict[float, float]:
    """
    등속 구간에서 속도 빈별 실측 모터 효율 룩업테이블 생성.

    P_mech = (F_aero + F_roll) * v        [역산된 기계적 출력]
    P_elec = V_motor * I_motor             [실측 전기 입력]
             또는 P_elec_corrected = (V_batt - I_batt*Rint) * I_batt

    eta_measured = P_mech / P_elec
    """
    rho = phys.air_density
    g   = phys.gravity
    m   = phys.mass_kg

    v_col_elec = None
    i_col_elec = None
    batt_v_col = None
    batt_i_col = None

    # 열 이름은 첫 번째 세그먼트에서 탐색
    if segments:
        cols = segments[0].columns
        v_col_elec = next((c for c in cols if 'Voltage_WS22' in c), None)
        i_col_elec = next((c for c in cols if 'Current_WS22' in c), None)
        batt_v_col = next((c for c in cols if 'BatteryVoltage' in c), None)
        batt_i_col = next((c for c in cols if 'BatteryCurrent' in c), None)

    bin_data: dict[float, list[float]] = {}

    for sub in segments:
        v_kmh = float(pd.to_numeric(sub[COL_SPEED], errors='coerce').mean())
        v_ms  = v_kmh / 3.6
        if v_ms <= 0:
            continue

        # 기계적 출력 역산
        f_aero  = 0.5 * rho * cda_m2 * v_ms**2
        f_roll  = crr * m * g
        p_mech  = (f_aero + f_roll) * v_ms

        # 전기 입력: 모터 직접 측정 우선, 없으면 배터리 전압강하 보정
        if v_col_elec and i_col_elec and v_col_elec in sub.columns:
            v_elec = pd.to_numeric(sub[v_col_elec], errors='coerce').mean()
            i_elec = pd.to_numeric(sub[i_col_elec], errors='coerce').mean()
            p_elec = float(v_elec * i_elec)
        elif batt_v_col and batt_i_col and rint_ohm > 0:
            # Rint 보정: P_elec = (V_batt - I*Rint) * I
            v_batt = pd.to_numeric(sub[batt_v_col], errors='coerce').mean()
            i_batt = pd.to_numeric(sub[batt_i_col], errors='coerce').mean()
            v_corrected = float(v_batt) - float(i_batt) * rint_ohm
            p_elec = v_corrected * float(i_batt)
        else:
            p_elec = float(pd.to_numeric(sub[COL_POWER], errors='coerce').mean())

        if not (np.isfinite(p_elec) and p_elec > 10.0 and np.isfinite(p_mech)):
            continue

        eta = float(np.clip(p_mech / p_elec, 0.3, 0.99))

        # 속도 빈에 할당
        v_bin = round(v_kmh / bin_size_kmh) * bin_size_kmh
        bin_data.setdefault(v_bin, []).append(eta)

    # 빈별 중앙값
    lookup = {v_bin: float(np.median(etas))
              for v_bin, etas in bin_data.items() if len(etas) >= 2}

    return lookup


def lookup_motor_eta(v_kmh: float, lookup: dict[float, float],
                     fallback: float = 0.92,
                     bin_size_kmh: float = 5.0) -> float:
    """속도에 가장 가까운 빈의 실측 eta 반환. 없으면 fallback."""
    if not lookup:
        return fallback
    v_bin = round(v_kmh / bin_size_kmh) * bin_size_kmh
    if v_bin in lookup:
        return lookup[v_bin]
    # 가장 가까운 빈으로 보간
    bins = np.array(list(lookup.keys()))
    closest = float(bins[np.argmin(np.abs(bins - v_kmh))])
    return lookup[closest]


# ─────────────────────────────────────────────
# Step 5: 구간 요약 (Pass 1 / Pass 2 공통)
# ─────────────────────────────────────────────

def segment_summary(
    segments: Iterable[pd.DataFrame],
    phys: PhysicalParams,
    *,
    dynamic_eta: bool,
    motor_eta_lookup: dict[float, float] | None = None,
    rint_ohm: float = 0.0,
) -> pd.DataFrame:
    """
    motor_eta_lookup 이 있으면 실측 eta 사용 (Pass 2),
    없으면 수식 eta 사용 (Pass 1).
    rint_ohm > 0 이면 P_elec 전압강하 보정.
    """
    batt_v_col = None
    batt_i_col = None
    v_col_elec = None
    i_col_elec = None

    rows = []
    for i, sub in enumerate(segments):
        # 열 탐색 (첫 유효 구간에서)
        if batt_v_col is None:
            batt_v_col = next((c for c in sub.columns if 'BatteryVoltage' in c), None)
            batt_i_col = next((c for c in sub.columns if 'BatteryCurrent' in c), None)
            v_col_elec = next((c for c in sub.columns if 'Voltage_WS22' in c), None)
            i_col_elec = next((c for c in sub.columns if 'Current_WS22' in c), None)

        v     = pd.to_numeric(sub[COL_SPEED], errors="coerce")
        pw    = pd.to_numeric(sub[COL_POWER], errors="coerce")
        v_avg_kmh = float(np.nanmean(v))
        v_ms      = v_avg_kmh / 3.6

        # P_elec: Rint 보정 가능하면 보정, 아니면 측정값 그대로
        if rint_ohm > 0 and batt_v_col and batt_i_col:
            v_batt = pd.to_numeric(sub[batt_v_col], errors='coerce').mean()
            i_batt = pd.to_numeric(sub[batt_i_col], errors='coerce').mean()
            v_corr = float(v_batt) - float(i_batt) * rint_ohm
            p_avg_w = float(v_corr * float(i_batt))
            if not np.isfinite(p_avg_w) or p_avg_w <= 0:
                p_avg_w = float(np.nanmean(pw))
        else:
            p_avg_w = float(np.nanmean(pw))

        # eta 결정
        if motor_eta_lookup is not None:
            # Pass 2: 실측 룩업
            eta_m   = lookup_motor_eta(v_avg_kmh, motor_eta_lookup)
            eta_eff = eta_m * phys.eta_drivetrain
        elif dynamic_eta:
            # Pass 1: 수식
            rpm_avg = rpm_from_ground_speed_m_s(v_ms)
            if COL_MOTOR_RPM in sub.columns:
                rpm_s = pd.to_numeric(sub[COL_MOTOR_RPM], errors="coerce")
                rpm_m = float(np.nanmean(rpm_s))
                if np.isfinite(rpm_m) and rpm_m >= 10.0:
                    rpm_avg = rpm_m
            eta_m   = motor_efficiency_formula(p_avg_w, rpm_avg)
            eta_eff = eta_m * phys.eta_drivetrain
        else:
            eta_eff = phys.eta_drivetrain

        rows.append({
            "segment_id":   i,
            "n_rows":       len(sub),
            "v_avg_kmh":    v_avg_kmh,
            "p_avg_w":      p_avg_w,
            "eta_effective": float(np.clip(eta_eff, 0.05, 0.999)),
        })
    return pd.DataFrame(rows)


# ─────────────────────────────────────────────
# 회귀 함수들
# ─────────────────────────────────────────────

def weighted_lstsq_2d(x: np.ndarray, y: np.ndarray, sw: np.ndarray) -> np.ndarray:
    X  = np.column_stack([x.astype(float), np.ones(len(x))])
    Xw = X * sw[:, None]
    yw = y.astype(float) * sw
    beta, _, _, _ = np.linalg.lstsq(Xw, yw, rcond=None)
    return beta


def huber_linear_fit_weighted(
    x: np.ndarray, y: np.ndarray, sw: np.ndarray,
    max_iter: int = 50, tol: float = 1e-6, k: float = 1.345,
) -> np.ndarray:
    beta = weighted_lstsq_2d(x, y, sw)
    y    = y.astype(float)
    X    = np.column_stack([x.astype(float), np.ones(len(x))])
    for _ in range(max_iter):
        r     = y - X @ beta
        mad   = np.median(np.abs(r - np.median(r)))
        scale = 1.4826 * mad if mad > 1e-12 else float(np.std(r))
        if scale < 1e-12:
            break
        u     = np.abs(r / (k * scale))
        w_h   = np.where(u <= 1.0, 1.0, (k * scale) / (np.abs(r) + 1e-12))
        beta_new = weighted_lstsq_2d(x, y, sw * np.sqrt(w_h))
        if np.max(np.abs(beta_new - beta)) < tol:
            beta = beta_new
            break
        beta = beta_new
    return beta


def _build_binned_points(
    v_avg_kmh, p_avg_w, eta_segment, phys, speed_bins, min_points_per_bin
):
    v_ms  = v_avg_kmh / 3.6
    valid = np.isfinite(v_ms) & np.isfinite(p_avg_w) & (v_ms > 0) & np.isfinite(eta_segment)
    v_avg_kmh, p_avg_w, eta_segment, v_ms = (
        v_avg_kmh[valid], p_avg_w[valid], eta_segment[valid], v_ms[valid])
    y_all = (p_avg_w * eta_segment) / v_ms

    binned_x, binned_y, binned_w = [], [], []
    for v_center in speed_bins:
        lo, hi = v_center - 2.5, v_center + 2.5
        m = (v_avg_kmh >= lo) & (v_avg_kmh < hi)
        n_bin = int(np.sum(m))
        if n_bin < min_points_per_bin:
            continue
        binned_x.append(float(np.mean(v_ms[m] ** 2)))
        binned_y.append(float(np.median(y_all[m])))
        binned_w.append(float(np.sqrt(n_bin)))

    return (np.array(binned_x), np.array(binned_y), np.array(binned_w),
            v_avg_kmh, v_ms, y_all)


def binned_regression(
    v_avg_kmh, p_avg_w, eta_segment, phys,
    speed_bins=None, min_points_per_bin=5,
    fit_method="ols", use_bin_weights=True,
) -> dict:
    speed_bins = speed_bins if speed_bins is not None else np.arange(30, 95, 5, dtype=float)
    x_arr, y_arr, w_arr, v_avg_kmh, v_ms, y_all = _build_binned_points(
        v_avg_kmh, p_avg_w, eta_segment, phys, speed_bins, min_points_per_bin)

    if len(x_arr) < 2:
        raise ValueError("속도 대역이 부족합니다. min_points_per_bin 또는 속도 범위를 조정하세요.")

    sw = w_arr if use_bin_weights else np.ones_like(w_arr)
    X  = np.column_stack([x_arr, np.ones_like(x_arr)])
    if fit_method == "huber":
        beta_h       = huber_linear_fit_weighted(x_arr, y_arr, sw)
        beta1, beta2 = float(beta_h[0]), float(beta_h[1])
        beta         = np.array([beta1, beta2])
    else:
        beta         = weighted_lstsq_2d(x_arr, y_arr, sw)
        beta1, beta2 = float(beta[0]), float(beta[1])

    y_pred    = X @ beta
    ss_res    = float(np.sum((y_arr - y_pred) ** 2))
    ss_tot    = float(np.sum((y_arr - np.mean(y_arr)) ** 2))
    r_squared = 1.0 - (ss_res / ss_tot) if ss_tot > 0 else float("nan")

    cda = (2.0 * beta1) / phys.air_density
    crr = beta2 / (phys.mass_kg * phys.gravity)
    cd  = cda / phys.frontal_area_m2 if (
        phys.frontal_area_m2 and phys.frontal_area_m2 > 0) else None

    return {
        "beta1_N_s2_m2": beta1, "beta2_N": beta2,
        "r_squared": r_squared,
        "cda_m2": cda, "crr": crr, "cd": cd,
        "binned_v2_m2_s2": x_arr, "binned_force_n": y_arr,
        "v2_all_m2_s2": v_ms**2, "y_all_n": y_all,
        "v_kmh_all": v_avg_kmh,
        "fit_method": fit_method, "use_bin_weights": use_bin_weights,
    }


def bootstrap_binned_regression(
    v_avg_kmh, p_avg_w, eta_segment, phys, *,
    n_boot, speed_bins=None, min_points_per_bin=5,
    fit_method="ols", use_bin_weights=True, seed=0,
) -> dict[str, np.ndarray]:
    rng        = np.random.default_rng(seed)
    n          = len(v_avg_kmh)
    speed_bins = speed_bins if speed_bins is not None else np.arange(30, 95, 5, dtype=float)
    cda_s, crr_s, r2_s = [], [], []
    for _ in range(n_boot):
        idx = rng.integers(0, n, size=n)
        try:
            r = binned_regression(v_avg_kmh[idx], p_avg_w[idx], eta_segment[idx],
                                  phys, speed_bins=speed_bins,
                                  min_points_per_bin=min_points_per_bin,
                                  fit_method=fit_method, use_bin_weights=use_bin_weights)
        except ValueError:
            continue
        cda_s.append(r["cda_m2"]); crr_s.append(r["crr"]); r2_s.append(r["r_squared"])
    if not cda_s:
        return {"cda_m2": np.array([]), "crr": np.array([]), "r_squared": np.array([])}
    return {"cda_m2": np.array(cda_s), "crr": np.array(crr_s), "r_squared": np.array(r2_s)}


# ─────────────────────────────────────────────
# 기타 유틸
# ─────────────────────────────────────────────

def save_segments_csv(segments, out_dir, prefix="SteadyState"):
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    for i, sub in enumerate(segments):
        v = float(np.nanmean(pd.to_numeric(sub[COL_SPEED], errors="coerce")))
        sub.to_csv(out_dir / f"{prefix}_{i:03d}_{round(v):d}kmh_{len(sub)}rows.csv",
                   index=False)


def discover_csv_logs(paths):
    files, seen = [], set()
    for raw in paths:
        p = Path(raw)
        if p.is_file() and p.suffix.lower() == ".csv":
            candidates = [p]
        elif p.is_dir():
            candidates = sorted(p.glob("*.csv"))
        else:
            candidates = [Path(e) for e in sorted(glob.glob(raw))
                          if Path(e).suffix.lower() == ".csv"]
            if not candidates:
                print(f"경고: 찾을 수 없음 — {raw}", file=sys.stderr)
        for f in candidates:
            if f.resolve() not in seen:
                seen.add(f.resolve())
                files.append(f)
    return files


def _print_result(label: str, res: dict, phys: PhysicalParams,
                  eta_mean: float, dynamic_eta: bool, use_bin_weights: bool) -> None:
    print(f"\n{'='*48}")
    print(f"  [{label}]")
    print(f"  공기밀도 rho    : {phys.air_density:.4f} kg/m³")
    print(f"  가변 모터 η    : {'실측 룩업' if '2' in label else ('수식' if dynamic_eta else '상수')}")
    print(f"  빈 가중        : {'예 (√세그먼트수)' if use_bin_weights else '아니오'}")
    print(f"  세그먼트 η 평균 : {eta_mean:.4f}")
    print(f"  추정 방법       : 빈 중앙값 + {res['fit_method'].upper()} 회귀")
    print(f"  CdA            : {res['cda_m2']:.4f} m²")
    if res["cd"] is not None:
        print(f"  Cd (A={phys.frontal_area_m2} m²) : {res['cd']:.4f}")
    print(f"  Crr            : {res['crr']:.5f}")
    print(f"  R²             : {res['r_squared']:.4f}")
    if res["beta2_N"] < 0:
        print("  경고: 굴러감 항(절편)이 음수입니다. 경사/바람/η 가정을 점검하세요.")
    print(f"{'='*48}")


# ─────────────────────────────────────────────
# main
# ─────────────────────────────────────────────

def main() -> int:
    parser = argparse.ArgumentParser(
        description="텔레메트리 → 실측 eta/Rint 보정 → Cd/Crr 2-pass 추정"
    )
    parser.add_argument("inputs", nargs="*", default=["."])
    parser.add_argument("--log", dest="log_csv", default=None)
    parser.add_argument("--save-segments-dir", default=None)
    parser.add_argument("--min-speed",    type=float, default=30.0)
    parser.add_argument("--min-power",    type=float, default=50.0)
    parser.add_argument("--window-size",  type=int,   default=30)
    parser.add_argument("--speed-tol",    type=float, default=0.5)
    parser.add_argument("--power-tol",    type=float, default=400.0)
    parser.add_argument("--max-v-delta",  type=float, default=0.3)
    parser.add_argument("--min-duration", type=float, default=20.0)
    parser.add_argument("--rho",          type=float, default=1.18)
    parser.add_argument("--air-temp-c",   type=float, default=None)
    parser.add_argument("--pressure-pa",  type=float, default=None)
    parser.add_argument("--pressure-hpa", type=float, default=None)
    parser.add_argument("--mass",         type=float, default=240.0)
    parser.add_argument("--eta",          type=float, default=0.97)
    parser.add_argument("--frontal-area", type=float, default=1.0)
    parser.add_argument("--min-per-bin",  type=int,   default=1)
    parser.add_argument("--regression",   choices=("ols", "huber"), default="huber")
    parser.add_argument("--bootstrap",    type=int,   default=0)
    parser.add_argument("--bootstrap-seed", type=int, default=42)
    parser.add_argument("--legacy",       action="store_true")
    parser.add_argument("--no-brake-filter",       action="store_true")
    parser.add_argument("--no-gear-filter",        action="store_true")
    parser.add_argument("--no-accel-filter",       action="store_true")
    parser.add_argument("--no-segment-std-filter", action="store_true")
    parser.add_argument("--max-mean-abs-accel",    type=float, default=None)
    parser.add_argument("--max-segment-speed-std", type=float, default=None)
    parser.add_argument("--max-throttle",          type=float, default=None)
    parser.add_argument("--no-dynamic-eta",        action="store_true")
    parser.add_argument("--no-bin-weights",        action="store_true")
    parser.add_argument("--no-power-cv-filter",    action="store_true")
    parser.add_argument("--max-power-cv",          type=float, default=None)
    parser.add_argument("--no-pass2",    action="store_true",
                        help="Pass 2 (실측 eta 재추정) 건너뛰기")
    parser.add_argument("--plot",        action="store_true")
    args = parser.parse_args()

    if args.pressure_pa is not None and args.pressure_hpa is not None:
        print("오류: --pressure-pa 와 --pressure-hpa 는 동시에 쓸 수 없습니다.", file=sys.stderr)
        return 2

    # 필터 설정
    if args.legacy:
        use_accel = use_seg_std = use_power_cv = None
        filt_brake = filt_gear = False
        reg_method = "ols"
        dynamic_eta = legacy_bin_weights = False
    else:
        legacy_bin_weights = True
        filt_brake  = not args.no_brake_filter
        filt_gear   = not args.no_gear_filter
        reg_method  = args.regression
        use_accel   = None if args.no_accel_filter else (
            args.max_mean_abs_accel if args.max_mean_abs_accel is not None else 0.12)
        use_seg_std = None if args.no_segment_std_filter else (
            args.max_segment_speed_std if args.max_segment_speed_std is not None else 0.45)
        use_power_cv = None if args.no_power_cv_filter else (
            args.max_power_cv if args.max_power_cv is not None else 0.38)
        dynamic_eta = not args.no_dynamic_eta

    ext_p = SteadyExtractParams(
        min_speed_kmh=args.min_speed, min_power_w=args.min_power,
        window_size=args.window_size, speed_tolerance=args.speed_tol,
        power_tolerance=args.power_tol, max_v_delta_kmh=args.max_v_delta,
        min_duration_s=args.min_duration,
        filter_brake_off=filt_brake, filter_gear_not_neutral=filt_gear,
        max_mean_abs_accel_kmh_s=use_accel,
        max_segment_speed_std_kmh=use_seg_std,
        max_throttle_pct=args.max_throttle,
        max_power_cv=use_power_cv,
    )

    rho_used = float(args.rho)
    if args.air_temp_c is not None:
        p_pa = args.pressure_pa or (
            float(args.pressure_hpa) * 100.0 if args.pressure_hpa else None)
        if p_pa:
            rho_used = air_density_from_pressure_temp(p_pa, float(args.air_temp_c))
        else:
            print("경고: --air-temp-c 만 지정됨. --rho 사용.", file=sys.stderr)

    fa   = args.frontal_area
    phys = PhysicalParams(
        air_density=rho_used, mass_kg=args.mass, eta_drivetrain=args.eta,
        frontal_area_m2=None if fa <= 0 else fa,
    )
    use_bin_weights = (not args.no_bin_weights) and legacy_bin_weights

    # CSV 로드
    log_files = ([Path(args.log_csv)] if args.log_csv
                 else discover_csv_logs(list(args.inputs)))
    log_files = [f for f in log_files if not f.name.startswith("SteadyState_")]
    if not log_files:
        print("분석할 CSV 로그가 없습니다.", file=sys.stderr)
        return 1

    all_segments: list[pd.DataFrame] = []
    all_dfs: list[pd.DataFrame] = []
    for lf in log_files:
        print(f"로드: {lf}")
        df = load_telemetry_csv(lf)
        all_dfs.append(df)
        segs, dt_used = extract_steady_segments(df, ext_p)
        print(f"  샘플 간격 ≈ {dt_used:.3f} s, 등속 구간 {len(segs)}개")
        all_segments.extend(segs)

    merged_df = pd.concat(all_dfs, ignore_index=True)

    if not all_segments:
        print("등속 구간이 없습니다. 필터를 완화해 보세요.", file=sys.stderr)
        return 1

    if args.save_segments_dir:
        save_segments_csv(all_segments, Path(args.save_segments_dir))

    # ── MPPT 효율 (참고용) ──
    mppt_df = analyze_mppt_efficiency(merged_df)
    print("\n=== MPPT 채널별 효율 ===")
    print(mppt_df)

    # ── 배터리 Rint (Pass 2 P_elec 보정용) ──
    rint_df, mean_rint = estimate_battery_rint(merged_df)
    print("\n=== 배터리 내부저항 추정 ===")
    if not rint_df.empty:
        print(rint_df.to_string(index=False))
        print(f"  → 평균 Rint = {mean_rint:.4f} Ω  (Pass 2 P_elec 보정에 사용)")
    else:
        print("  데이터 부족으로 추정 불가. Rint 보정 생략.")

    # ══════════════════════════════════════
    # Pass 1: 수식 eta → 초기 Cd/Crr
    # ══════════════════════════════════════
    summ1 = segment_summary(all_segments, phys,
                            dynamic_eta=dynamic_eta, motor_eta_lookup=None,
                            rint_ohm=0.0)
    vk1  = summ1["v_avg_kmh"].to_numpy()
    pk1  = summ1["p_avg_w"].to_numpy()
    eta1 = summ1["eta_effective"].to_numpy()
    res1 = binned_regression(vk1, pk1, eta1, phys,
                             min_points_per_bin=args.min_per_bin,
                             fit_method=reg_method, use_bin_weights=use_bin_weights)
    _print_result("Pass 1 — 수식 eta", res1, phys,
                  float(np.mean(eta1)), dynamic_eta, use_bin_weights)
    
    motor_eta_lookup = build_motor_eta_lookup(
        all_segments,
        cda_m2=res1["cda_m2"],
        crr=res1["crr"],
        phys=phys,
        rint_ohm=mean_rint,
    )
    if motor_eta_lookup:
        print(f"\n=== 실측 모터 효율 룩업 ({len(motor_eta_lookup)}개 속도 빈) ===")
        for v_bin in sorted(motor_eta_lookup):
            print(f"  {v_bin:.0f} km/h : η = {motor_eta_lookup[v_bin]:.4f}")
    else:
        print("\n실측 모터 효율 룩업 생성 실패 → Pass 2 생략")
        return 0

    if args.no_pass2:
        return 0

    # ══════════════════════════════════════
    # Pass 2: 실측 eta + Rint 보정 → 최종 Cd/Crr
    # ══════════════════════════════════════
    # 2-1. Pass 1 결과로 실측 모터 효율 룩업테이블 생성
    motor_eta_lookup = build_motor_eta_lookup(
        all_segments,
        cda_m2=res1["cda_m2"],
        crr=res1["crr"],
        phys=phys,
        rint_ohm=mean_rint,
    )
    if motor_eta_lookup:
        print(f"\n=== 실측 모터 효율 룩업 ({len(motor_eta_lookup)}개 속도 빈) ===")
        for v_bin in sorted(motor_eta_lookup):
            print(f"  {v_bin:.0f} km/h : η = {motor_eta_lookup[v_bin]:.4f}")
    else:
        print("\n실측 모터 효율 룩업 생성 실패 → Pass 2 생략")
        return 0

    # 2-2. 실측 eta + Rint 보정 P_elec으로 재추정
    summ2 = segment_summary(all_segments, phys,
                            dynamic_eta=dynamic_eta,
                            motor_eta_lookup=motor_eta_lookup,
                            rint_ohm=mean_rint)
    vk2  = summ2["v_avg_kmh"].to_numpy()
    pk2  = summ2["p_avg_w"].to_numpy()
    eta2 = summ2["eta_effective"].to_numpy()
    res2 = binned_regression(vk2, pk2, eta2, phys,
                             min_points_per_bin=args.min_per_bin,
                             fit_method=reg_method, use_bin_weights=use_bin_weights)
    _print_result("Pass 2 — 실측 eta + Rint 보정", res2, phys,
                  float(np.mean(eta2)), dynamic_eta, use_bin_weights)

    # Pass 1 vs Pass 2 변화량
    print("\n=== Pass 1 → Pass 2 변화 ===")
    print(f"  Cd  : {res1['cd']:.4f} → {res2['cd']:.4f}"
          f"  (Δ {res2['cd']-res1['cd']:+.4f})" if res1['cd'] and res2['cd'] else "")
    print(f"  CdA : {res1['cda_m2']:.4f} → {res2['cda_m2']:.4f}"
          f"  (Δ {res2['cda_m2']-res1['cda_m2']:+.4f})")
    print(f"  Crr : {res1['crr']:.5f} → {res2['crr']:.5f}"
          f"  (Δ {res2['crr']-res1['crr']:+.5f})")
    print(f"  R²  : {res1['r_squared']:.4f} → {res2['r_squared']:.4f}")

    # 부트스트랩 (Pass 2 기준)
    if args.bootstrap > 0:
        boot = bootstrap_binned_regression(
            vk2, pk2, eta2, phys,
            n_boot=args.bootstrap, min_points_per_bin=args.min_per_bin,
            fit_method=reg_method, use_bin_weights=use_bin_weights,
            seed=args.bootstrap_seed)
        if boot["cda_m2"].size > 0:
            pct = lambda a, q: float(np.percentile(a, q))
            print(f"\n  부트스트랩 {args.bootstrap}회 (Pass 2): "
                  f"CdA [{pct(boot['cda_m2'],2.5):.4f}, {pct(boot['cda_m2'],97.5):.4f}] m², "
                  f"Crr [{pct(boot['crr'],2.5):.5f}, {pct(boot['crr'],97.5):.5f}]")

    if args.plot:
        try:
            import matplotlib.pyplot as plt
            fig, axes = plt.subplots(1, 2, figsize=(14, 5))
            for ax, res, label in [(axes[0], res1, "Pass 1"), (axes[1], res2, "Pass 2")]:
                v2  = res["v2_all_m2_s2"]
                y   = res["y_all_n"]
                bx  = res["binned_v2_m2_s2"]
                by  = res["binned_force_n"]
                b1, b2 = res["beta1_N_s2_m2"], res["beta2_N"]
                xl  = np.linspace(float(np.min(bx))*.8, float(np.max(bx))*1.2, 100)
                ax.scatter(v2, y, s=8, alpha=0.35, c="0.7", label="Raw")
                ax.scatter(bx, by, s=80, c="red", label="Binned median")
                ax.plot(xl, b1*xl+b2, "b-", lw=2, label="Fit")
                ax.set_xlabel("v² (m²/s²)")
                ax.set_ylabel("F (N)")
                ax.set_title(f"{label}  R²={res['r_squared']:.4f}")
                ax.legend(); ax.grid(True)
            plt.tight_layout()
            plt.show()
        except ImportError:
            print("matplotlib 없음 — --plot 무시", file=sys.stderr)

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
