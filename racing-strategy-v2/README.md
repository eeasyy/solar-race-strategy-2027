# Solar Race Strategy (BWSC 등)

MATLAB 기반 전략 모델과, 텔레메트리 CSV에서 등속 구간을 뽑아 **CdA·Crr**을 추정하는 **Python 스크립트**가 포함되어 있습니다.

---

## 구성 요약

| 파일 | 설명 |
|------|------|
| `ChallengerStrategy.m` | 일조·경사·주행 시간·차량 성능 등을 반영해 구간별 최대 평균 속도·SoC를 이진 탐색으로 추정 |
| `cdcrrestimator_final.m` | `SteadyState_*.csv` 등속 구간 파일들을 읽어 빈별 중앙값 회귀로 **Cd·Crr** 추정 |
| `SteadyState.m` | `LOG_full.csv`에서 등속 후보 구간을 찾아 `SteadyState_*.csv`로 저장 |
| `steady_state_cda_crr.py` | 위 파이프라인을 Python 한 번에 처리(추출 + 회귀 + 선택적 부트스트랩) |
| `SolarData.txt`, `FinalDaySolar.txt` | 일조 입력 데이터 |
| `requirements-telemetry.txt` | Python 의존성 |

자세한 이론·모델 설명은 `solar-race-strategy.pdf`를 참고하세요.

---

## GitHub에 올리기

올릴 수 있습니다. 이 폴더는 원래 git 저장소가 아니므로, 한 번 초기화한 뒤 원격만 연결하면 됩니다.

1. [GitHub](https://github.com/new)에서 새 저장소(빈 repo)를 만듭니다.  
2. 터미널에서:

```bash
cd "/path/to/solar-race-strategy-2027-main 2"
git init
git add .
git commit -m "Initial commit: MATLAB strategy + Python telemetry CdA/Crr"
git branch -M main
git remote add origin https://github.com/<사용자명>/<저장소명>.git
git push -u origin main
```

`.gitignore`에 **`LOG_full.csv`**(용량 약 95MB)와 **`SteadyState*.csv`** 등이 들어 있어 기본적으로 커밋되지 않습니다. 로그를 반드시 repo에 넣으려면 [Git LFS](https://git-lfs.github.com/)를 쓰거나, 짧은 샘플 CSV만 올리는 방식을 권장합니다.

---

## Python: 텔레메트리 → CdA·Crr

### 원리

등속에 가까운 구간에서 \(F \approx P\,\eta / v\) 로 힘(N)을 두고,  
\(F \approx \frac{1}{2}\rho\,\mathrm{CdA}\,v^2 + C_{rr} m g\) 형태로 **\(v^2\)–\(F\)** 선형 회귀 → **CdA**, **Crr** (필요 시 전면적 \(A\)로 나눠 Cd).

### 설치

```bash
pip install -r requirements-telemetry.txt
```

### 실행 예시

```bash
# 단일 로그 (기본: 필터 + 가변 모터 η + 빈 가중 Huber)
python3 steady_state_cda_crr.py --log LOG_full.csv

# 불확실성 구간(부트스트랩)
python3 steady_state_cda_crr.py --log LOG_full.csv --bootstrap 400

# MATLAB SteadyState + cdcrrestimator 에 가깝게 (상수 η, OLS, 빈 가중 없음 등)
python3 steady_state_cda_crr.py --log LOG_full.csv --legacy

# 이상기체로 공기밀도 (기온 °C + 기압)
python3 steady_state_cda_crr.py --log LOG_full.csv --air-temp-c 25 --pressure-hpa 1013

# 등속 구간만 CSV로 저장
python3 steady_state_cda_crr.py --log LOG_full.csv --save-segments-dir ./steady_segments

# F–v² 플롯
python3 steady_state_cda_crr.py --log LOG_full.csv --plot
```

### 주요 옵션

- **물리**: `--mass`, `--rho` 또는 `--air-temp-c` + `--pressure-pa` / `--pressure-hpa`, `--eta`, `--frontal-area`
- **등속 추출**: `--min-speed`, `--min-duration`, `--speed-tol`, `--power-tol`, `--window-size` 등 (`SteadyState.m` 대응)
- **품질**: `--no-brake-filter`, `--no-gear-filter`, `--no-dynamic-eta`, `--no-bin-weights`, `--no-power-cv-filter` 등
- **회귀**: `--regression ols|huber`, `--min-per-bin`

CSV에는 최소한 `Speed (km/h)`, `Motor Power In (W)` 열이 있어야 합니다. 있으면 `Brake`, `Gear`, `Motor RPM`, `Timestamp` 등을 추가로 활용합니다.

### 한계

경사·바람·정확한 국소 공기밀도가 없으면 **체계 오차**가 남습니다. 부트스트랩·Huber·필터는 **산포·이상치** 완화에 도움이 되지만, 그 편향을 없애지는 못합니다.

---

## MATLAB 워크플로

1. `SteadyState.m` 실행 → `SteadyState_*.csv` 생성  
2. `cdcrrestimator_final.m` 실행 → **Cd**, **Crr**, \(R^2\) 출력  
3. `ChallengerStrategy.m` 상단 고정 파라미터(`Cd`, `Crr`, `m` 등)에 반영 후 전략 시뮬레이션

`cdcrrestimator.m` 언급은 구버전일 수 있으며, 현재 폴더 기준으로는 **`cdcrrestimator_final.m`** + **`SteadyState.m`** 조합이 맞습니다.

---

## 참고 (기존 메모)

행렬 연산이 많아 MATLAB으로 작성되었습니다. 회귀로 등속 구간에서 모터 힘 ≈ 저항의 합을 가정해 Cd·Crr을 구하고, \(R^2\)로 적합도를 볼 수 있습니다. 등속 구간을 많이·깨끗이 넣을수록 추정이 안정적입니다.
