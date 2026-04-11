# Solar Race Strategy (BWSC 등)

**MATLAB 기반 전략 모델**과, 텔레메트리 CSV에서 등속 구간을 뽑아 **Physical Coeifficient**을 추정하는 **Python 스크립트**가 포함되어 있습니다.

---

## 구성 요약

| 파일 | 설명 |
|------|------|
| `ChallengerStrategy.m` | 일조·경사·주행 시간·차량 성능 등을 반영해 구간별 최대 평균 속도·SoC를 이진 탐색으로 추정 |
| `SteadyState_*.csv` | 등속 구간 파일들을 읽어 빈별 중앙값 회귀로 **Cd·Crr** 추정 |
| `SteadyState.m` | `LOG_full.csv`에서 등속 후보 구간을 찾아 `SteadyState_*.csv`로 저장 |
| `steady_state_coefficients.py` | 등속 구간 파일들을 읽어 빈별 중앙값 회귀로 **Cd·Crr , motor·MPPT efficiency** 추정(추출 + 회귀 + 선택적 부트스트랩) |
| `SolarData.txt`, `FinalDaySolar.txt` | 일조 입력 데이터 |

`ChallengerStrategy.m`의 자세한 이론·모델 설명 및 simulation 원리는 `solar-race-strategy.pdf`를 참고하세요.
`steady_state_coefficients.py`는 기본적으로 대구에서 측정한 `telemetry_log`에서 **유의미한** 등속 주행 구간만을 추출하여 이를 바탕으로 MPPT 채널별 효율, 배터리 내부 저항, 실측 모터 효율 및 CdA, Crr을 출력합니다. 출력 예시는 다음과 같습니다.

**분석 환경**
| 항목 | 값 |
|---|---|
| 공기밀도 ρ | 1.1800 kg/m³ |
| 모터 효율 모델 | 수식 기반 (ChallengerStrategy.m) |
| 회귀 방법 | 빈 중앙값 + Huber 회귀 |
| 속도 빈 가중 | √(세그먼트 수) |

**데이터 로그 현황**

| 파일명 | 샘플 간격 | 등속 구간 수 |
|---|---|---|
| telemetry_log_2025-05-11-09-10-12.csv | 2.002 s | 0 |
| telemetry_log_2025-05-11-09-24-57_(40km_cruise_control) (1).csv | 1.988 s | 1 |
| telemetry_log_2025-05-11-09-24-57_(40km_cruise_control) (2).csv | 1.988 s | 1 |
| telemetry_log_2025-05-11-09-24-57_(40km_cruise_control).csv | 1.988 s | 1 |
| telemetry_log_2025-05-11-09-52-03_(50km_cruisie_control) (1).csv | 1.989 s | 1 |
| telemetry_log_2025-05-11-09-52-03_(50km_cruisie_control).csv | 1.989 s | 1 |
| telemetry_log_2025-05-11-09-58-06_(60km_cruise_control) (1).csv | 1.988 s | 0 |
| telemetry_log_2025-05-11-09-58-06_(60km_cruise_control).csv | 1.988 s | 0 |
| telemetry_log_2025-05-11-10-06-39.csv | 2.000 s | 0 |
| telemetry_log_2025-05-11-12-21-12_test2.csv | 0.492 s | 1 |
| telemetry_log_2025-05-11-13-32-27.csv | 0.492 s | 2 |
| telemetry_log_2025-05-11-14-00-37_(Yehwan) (1).csv | 0.492 s | 0 |
| telemetry_log_2025-05-11-14-00-37_(Yehwan).csv | 0.492 s | 0 |
| telemetry_log_2025-05-11-14-09-23_(Yehwan).csv | 0.504 s | 1 |
| telemetry_log_2025-05-11-14-32-59 (1).csv | 0.484 s | 0 |
| telemetry_log_2025-05-11-14-32-59.csv | 0.484 s | 0 |
| telemetry_log_2025-05-12-21-29-07_(lv_9).csv | 0.492 s | 0 |
| telemetry_log_2025-05-12-22-02-18.csv | 0.493 s | 0 |

총 **11개** 등속 구간이 회귀에 사용되었습니다.

---

**Cd / Crr 추정 결과 (Pass 1)**

| 항목 | 값 |
|---|---|
| CdA | 0.1334 m² |
| **Cd** (전면적 A = 1.0 m²) | **0.1334** |
| **Crr** | **0.00895** |
| R² | 0.9562 |
| 세그먼트 평균 η | 0.9201 |

> R² = 0.9562로 회귀 신뢰도가 높습니다.

---

**MPPT 채널별 효율**

| 채널 | 평균 효율 | 평균 MOSFET 온도 (°C) | 유효 샘플 수 |
|---|---|---|---|
| MPPT1 | 99.94% | 40.59 | 9,240 |
| MPPT2 | 98.21% | 42.26 | 9,539 |
| MPPT3 | 96.73% | 40.73 | 9,281 |

---

**배터리 내부저항 (Rint) 추정**

SOC 구간별 선형 회귀 (`V = -R_int · I + V_oc`) 결과입니다.

| SOC (%) | R_int (Ω) | V_oc 추정 (V) | 샘플 수 |
|---|---|---|---|
| 84 | 0.0725 | 133.996 | 154 |
| 86 | 0.1298 | 133.105 | 338 |
| 87 | 0.1280 | 133.591 | 220 |
| 88 | 0.1230 | 133.880 | 418 |
| 89 | 0.1198 | 134.033 | 583 |
| 90 | 0.1072 | 134.236 | 371 |
| 92 | 0.1140 | 134.603 | 2,153 |
| 93 | 0.1258 | 134.713 | 2,271 |
| 94 | 0.1224 | 134.778 | 1,453 |
| 95 | 0.1225 | 134.926 | 37 |
| 96 | 0.1012 | 133.896 | 117 |
| 97 | 0.1067 | 134.608 | 24 |
| 98 | 0.0973 | 134.481 | 211 |
| 99 | 0.1283 | 134.797 | 486 |
| 100 | 0.1127 | 135.808 | 3,482 |

**평균 Rint = 0.1141 Ω** (Pass 2 P_elec 보정에 사용 예정)

> V_oc ~134–136 V는 팩 전체 전압 기준입니다. 셀당 내부저항은 직렬 셀 수로 나눠 환산하세요.

---

**실측 모터 효율 룩업 (Pass 1 기반)**

| 속도 (km/h) | 실측 모터 효율 η |
|---|---|
| 40 | 0.9244 |
| 50 | 0.8908 |
| 70 | 0.9511 |

> Pass 2 실행 시 위 룩업테이블과 Rint 보정이 적용되어 Cd/Crr이 재추정됩니다.
> Pass 2를 건너뛰려면 `--no-pass2` 플래그를 사용하세요.

---

## 실행 방법

원래 의도는 pass1에서 구한 모터 룩업 테이블, MPPT의 실측 효율과 배터리 내부 저항의 변화로 pass2 CdA, Crr을 더욱 정밀하게 측정할 생각이었기에 구현까지 완료하였지만 실제 측정 환경을 정확히 대입할수 없기에 pass2를 거치면 오히려 오차가 누적되었습니다. 현재 코드에는 pass2가 포함되어있으므로 실행할때는 반드시 터미널에서 `python3 steady_state_coefficients.py --no-pass2` 명령어를 이용해주세요.

```bash
# Pass 1만 실행
python3 steady_state_cda_crr.py --no-pass2

# Pass 1 + Pass 2 전체 실행
python3 steady_state_cda_crr.py

# 특정 파일 지정
python3 steady_state_cda_crr.py --log telemetry_log.csv

# F vs v² 플롯 출력
python3 steady_state_cda_crr.py --plot

# 부트스트랩 신뢰구간 추가
python3 steady_state_cda_crr.py --bootstrap 400
```


## Python: 텔레메트리 → CdA·Crr, motor efficiency, MPPT efficiency

### 원리

등속에 가까운 구간에서 \(F \approx P\,\eta / v\) 로 힘(N)을 두고,  
\(F \approx \frac{1}{2}\rho\,\mathrm{CdA}\,v^2 + C_{rr} m g\) 형태로 **\(v^2\)–\(F\)** 선형 회귀 → **CdA**, **Crr** (필요 시 전면적 \(A\)로 나눠 Cd).
이 스크립트는 솔라카가 등속 주행(Steady-state)을 유지하는 구간을 추출하여, 차량이 이겨내고 있는 **총 주행 저항(공기저항 + 구름저항)**과 모터가 발생시키는 기계적 출력이 동적 평형을 이룬다는 물리적 원리를 이용합니다.

1단계: 실제 구동 전력 도출
단순한 배터리 입출력 파워가 아닌, 모터 컨트롤러(WS22)에 실제로 인가되는 전압과 전류를 곱해 순수 전기적 입력값(P =V×I)을 로그를 바탕으로 정확히 계산합니다.

2단계: 저항력(F) 역산
구동계와 모터의 가변 효율(η)을 반영하여, 속도(v)에 따른 실제 기계적 저항력을 도출합니다.

3단계: 선형 회귀
**가중치 기반 선형 회귀(Huber / OLS)**를 수행합니다.
도출된 직선의 기울기에서 공기역학적 항력 면적(CdA)을, y절편에서 구름저항계수(Crr)를 추정합니다. 결정 계수를 이용해 신뢰도를 검증할 수 있습니다. (입력된 전면적 A가 있다면 Cd 값도 추가 산출)

4단계: 주행 저항 추출과 더불어, 텔레메트리 데이터를 활용해 솔라카의 3대 핵심 시스템 효율을 자동으로 추출합니다.
**MPPT 변환 효율**: 각 채널별 입력 전력(IN_W) 대비 출력 전력(OUT_W)을 계산하여 실주행 환경의 변환 효율 및 온도(MOSFET) 특성을 추출합니다.

**배터리 내부 저항**: 가·감속 시 발생하는 전류 변화(ΔI)와 전압 강하(ΔV)를 선형 회귀하여 SOC 구간별 내부 저항값을 추정합니다.

**모터 2D 효율 맵**: 역추정된 기계적 저항과 실제 소모 전력을 매핑하여 RPM 및 부하에 따른 모터 효율 곡선 데이터를 생성합니다.

### 주요 옵션

터미널 실행 전 고정값을 조정할 수 있습니다.
- **물리**: `--mass`질량, `--rho`공기 밀도 또는 `--air-temp-c`기온 + `--pressure-pa` / `--pressure-hpa`기상데이터 기반 이상 기체 밀도, `--eta`, `--frontal-area`전면투영면적
- **등속 추출**: `--min-speed`, `--min-duration`, `--speed-tol`, `--power-tol`, `--window-size` 등 (`SteadyState.m` 대응), 등속 추출 조건을 변경할 수 있습니다.
- **품질**: `--no-brake-filter`, `--no-gear-filter`, `--no-dynamic-eta`, `--no-bin-weights`, `--no-power-cv-filter` 등
- **회귀**: `--regression ols|huber`, `--min-per-bin` 빈의 개수. 자세한 내용은 하단의 **참고** 부분을 참고하세요.

CSV에는 최소한 `Speed (km/h)`, `Motor Power In (W)` 열이 있어야 합니다. 있으면 `Brake`, `Gear`, `Motor RPM`, `Timestamp` 등을 추가로 활용합니다.

### 한계

경사·바람·정확한 국소 공기밀도가 없으면 **체계 오차**가 남습니다. 부트스트랩·Huber·필터는 **산포·이상치** 완화에 도움이 되지만, 그 편향을 없애지는 못합니다.

---

## 전체 workflow

1. `steady_state_coefficients` 실행  **Cd**, **Crr**, \(R^2\) , **MPPT efficiency**, **Motor Efficiency**출력
2. `ChallengerStrategy.m` 상단 고정 파라미터(`Cd`, `Crr`, `m` 등)에 반영 후 전략 시뮬레이션

---

## 참고

행렬 연산이 많아 `ChallengerStrategy.m`은 MATLAB으로 작성되었습니다.

자연 환경에서의 실주행 텔레메트리 데이터(Raw Data)는 미세한 노면 경사, 돌풍(Gust), 조향 변화 등으로 인해 파워 요동(Noise)이 심합니다. 이 원시 데이터를 그대로 선형 회귀에 투입하면 국지적인 이상치(Outlier)에 의해 CdA와 Crr 값이 크게 왜곡될 수 있습니다. 이를 방지하기 위해 데이터를 특정 속도 대역(Bin)으로 묶어 노이즈를 상쇄하는 기법을 적용합니다.

구간 그룹화 (Grouping): 추출된 등속 구간들을 30, 35, 40... 90km/h 등 일정 간격의 속도 대역(Bin)으로 분류합니다.

노이즈 상쇄 (Median Filter): 각 속도 대역 내에서 가장 안정적인 기계적 힘(F)의 중앙값(Median)과 속도 제곱의 평균을 추출합니다. 이 과정을 통해 미세한 맞바람이나 뒷바람에 의한 편차가 1차적으로 상쇄됩니다.

가중치 부여 (Weighting): 더 많은 주행 데이터(세그먼트)가 모인 속도 대역일수록 통계적 신뢰도가 높다고 판단하여, 해당 빈에 (n=세그먼트 수)에 비례하는 가중치를 부여합니다.

강건한 회귀 분석 (Robust Regression)
도출된 각 속도 빈의 대푯값들을 이을 때, 일반적인 최소제곱법(OLS) 대신 Huber IRLS (Iteratively Reweighted Least Squares) 알고리즘을 기본으로 사용합니다. 이를 통해 완전히 튀는 비정상 데이터 포인트가 회귀선(공기저항 계수)을 끌어내리는 현상을 강력하게 방어합니다.