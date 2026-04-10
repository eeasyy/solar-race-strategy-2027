clear; clc;

% 1. 데이터 로드
filename = 'LOG_full.csv';
opts = detectImportOptions(filename);
opts.VariableNamingRule = 'preserve';
T = readtable(filename, opts);

%% -----------------------------------------------------------------------
% 2. 강화된 검색 파라미터 (이 수치들이 결과의 퀄리티를 결정합니다)
% -----------------------------------------------------------------------
MIN_SPEED = 30;           
MIN_POWER = 50;           % 내리막(회생제동/관성주행) 배제를 위해 상향
DT = 0.5;                 

% [핵심 필터]
WINDOW_SIZE = 30;         % 창 크기 확대 (15초 분량)
SPEED_TOLERANCE = 0.5;   % 속도 표준편차 (매우 엄격하게)
POWER_TOLERANCE = 400.0;   % 파워 표준편차 (W) - 파워가 요동치면 제외
MAX_V_DELTA = 0.3;        % 시작/끝 속도 차이 (km/h) - 0에 가까울수록 순수 등속
MIN_DURATION = 20;        % 최소 유지 시간 (20초 이상 권장)

min_rows = MIN_DURATION / DT; 

%% -----------------------------------------------------------------------
% 3. 다중 조건 필터링 스캔
% -----------------------------------------------------------------------
speed = T.('Speed (km/h)');
power = T.('Motor Power In (W)');

% 이동 표준편차 계산
s_std = movstd(speed, [WINDOW_SIZE-1 0]);
p_std = movstd(power, [WINDOW_SIZE-1 0]);

% 조건 1: 속도와 파워가 일정 기준 이상
mask_base = (speed >= MIN_SPEED) & (power >= MIN_POWER);

% 조건 2: 속도와 파워가 모두 안정적 (표준편차 필터)
mask_steady = (s_std < SPEED_TOLERANCE) & (p_std < POWER_TOLERANCE);

% 최종 마스크
target_mask = mask_base & mask_steady;

%% -----------------------------------------------------------------------
% 4. 구간 정밀 검증 및 CSV 저장
% -----------------------------------------------------------------------
diff_mask = diff([0; target_mask; 0]);
start_idx = find(diff_mask == 1);
end_idx = find(diff_mask == -1) - 1;

valid_count = 0;
fprintf('\n=== 고정밀 등속 구간 추출 시작 (검증 단계 포함) ===\n');

for i = 1:length(start_idx)
    idx_range = start_idx(i):end_idx(i);
    interval_rows = length(idx_range);
    
    if interval_rows >= min_rows
        % [검증] 구간 시작과 끝의 속도 차이 계산 (Delta V)
        v_start = speed(start_idx(i));
        v_end = speed(end_idx(i));
        v_delta = abs(v_start - v_end);
        
        % 시작/끝 속도가 거의 같아야만 '진짜 등속'으로 인정
        if v_delta <= MAX_V_DELTA
            valid_count = valid_count + 1;
            v_avg = mean(speed(idx_range));
            p_avg = mean(power(idx_range));
            
            % 파일 저장
            T_sub = T(idx_range, :);
            file_out = sprintf('SteadyState_%02dkmh_%drows.csv', round(v_avg), interval_rows);
            writetable(T_sub, file_out);
            
            fprintf('[구간 %02d] %5.1f km/h | %4d행 | Delta V: %.2f | 저장: %s\n', ...
                    valid_count, v_avg, interval_rows, v_delta, file_out);
        end
    end
end

fprintf('\n추출 완료: 총 %d개의 고정밀 구간이 생성되었습니다.\n', valid_count);