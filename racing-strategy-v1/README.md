# Solar Car Race Strategy Model Overview

행렬을 이용한 연산이 많아 MATLAB에서 작성.
cdcrrestimator.m, ChallengerStrategy.m으로 구성됨. cdcrrestimator.m을 실행해서 Cd, Crr을 구한 뒤, ChallengerStrategy.m에서 fixed parameter setting에 입력하면 대회 기간동안 배터리가 닳지 않는 선에서 달릴 수 있는 평균 속도를 구할 수 있음. (6일동안 동일한 환경에서 서로 다른 태양광 자동차들 중 평균 속도가 가장 높은 자동차가 가장 빨리 결승선에 도달하므로 이를 통해 상대적인 순위 결정 가능)

# cdcrrestimator.m
회귀분석으로 등속인 구간에서 모터의 힘 = 저항의 합으로 가정하여 공기 저항 계수와 (Cd), 구름저항(Crr) 계수를 구함. (LOG_35...LOG_90 등 7개의 구간을 2025 대회 로그에서 추출한 결과 Cd = 0.18, Crr = 0.002) 결정계수 R^2을 통해서 도출한 계수의 신뢰도를 판정함. 일반적으로 0.9이상이어야 신뢰성이 높다고 판단, 현재는 0.77 수준이므로 등속 구간을 많이 추출하여 입력할수록 더욱 정확한 값이 나오리라 예상
(결과 그래프 sampleimage.png첨부, 빨간 점이 입력한 등속 구간 데이터)

# ChallengerStrategy.m
대회 기간중 총 일조량의 예측 데이터(Solardata.txt)입력되어 경사도, 태양광의 각도, 주행시간, 차량 성능 등등 종합적으로 고려하여 계산한 SOC를 바탕으로 세 개의 checkpoint에 도착하는 예상 시간과 평균 속도를 구함. (자세한 설명은 solar-race-strategy.pdf첨부)
