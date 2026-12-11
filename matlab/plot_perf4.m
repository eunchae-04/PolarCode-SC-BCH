% plot_perf.m
% polar_flip_sim 이 만든 perf_N*_R*.csv 를 읽어서 그래프를 그린다. (results 및 하위 폴더 전부)
%   <이름>.png        : FER / BER  (BCH 없이: SC, 패턴 뒤집기, SC-Flip 3종, 패턴 단위 SC-Flip, SCL L=2/4/8)
%   <이름>_bch.png    : FER / BER  (BCH 사용: SC, SC+BCH, SC+BCH+CRC, BCH-SC-Flip, BCH+SC-Flip 3종, 비교용 SC-Flip(|LLR|), SCL L=8)
%   <이름>_cx.png     : 계산량(가로, SC 1회 = 1) 대비 FER(세로)
%   <이름>_diag.png   : SC의 "첫 번째 오류 비트"가 시작 인덱스 집합 / |LLR| 하위 T 안에 있는 비율, 틀린 정보 비트 수 분포
% 폴더 구조: <root>/matlab (이 파일), <root>/results (csv 읽기 + 그래프 저장)
%
% 오류가 0개 관측된 점은 FER = 0 이 아니라 "관측한 프레임 수로는 못 본 것"이므로,
% 로그 축에서 사라지지 않도록 상한(오류 0개일 때의 95% 상한 = 3 / 프레임 수)을
% 속이 빈 아래쪽 삼각형(v)으로 표시한다. 실제 FER은 그 값보다 작다.
%
% 계산량 정의 (SC 디코딩 1회 = 1):
%   SC, SC+BCH, SC+패턴 뒤집기 = 1 (BCH 신드롬/패턴 매칭은 SC 1회에 비해 매우 작아 무시)
%   SC-Flip 계열 = 프레임당 평균 SC 실행 횟수 (csv의 *_runs)
%   SCL(L) ≈ L (경로 L개를 유지하므로 SC의 약 L배. 정렬/복사 비용은 무시한 근사)
clear; close all;

thisDir = fileparts(mfilename('fullpath'));
resDir  = fullfile(thisDir, '..', 'results/result-polar_flip_sim(T=30, W=0, P=8)');
files = dir(fullfile(resDir, '**', 'perf_N256_R1_2.csv'));
if isempty(files)
    error('perf csv를 찾을 수 없습니다: %s (먼저 src_c에서 ./polar_flip_sim 을 실행하세요)', resDir);
end

% 곡선 15개 (번호는 아래 idx 묶음에서 사용)
nm = {'SC', 'SC + BCH', 'SC + pattern flip', 'SC-Flip (start idx)', 'SC-Flip (T lowest |LLR|)', ...        % 1-5
      'SC-Flip (\omega=2)', 'SCL L=2', 'SCL L=4', 'SCL L=8', 'SC+BCH+CRC (correct only)', ...              % 6-10
      'BCH-SC-Flip', 'SC-Flip (pattern, forced)', 'BCH + SC-Flip (start idx)', ...                          % 11-13
      'BCH + SC-Flip (T lowest |LLR|)', 'BCH + SC-Flip (\omega=2)'};                                        % 14-15
col = [0.0000 0.4470 0.7410;  0.4940 0.1840 0.5560;  0.8500 0.3250 0.0980;  0.4660 0.6740 0.1880;  0.3010 0.7450 0.9330;
       0.0000 0.6000 0.5000;  0.9290 0.6940 0.1250;  0.7500 0.4000 0.1000;  0.6350 0.0780 0.1840;  0.3000 0.3000 0.3000;
       0.9000 0.2000 0.6000;  0.1000 0.1000 0.1000;  0.5000 0.8000 0.2000;  0.2000 0.2000 0.8000;  0.8000 0.0000 0.8000];
mk  = {'o', 'd', 's', 'v', 'p', 'h', '^', '^', '^', 'x', '*', '+', 'v', 'p', 'h'};
idxMain = [1 3 4 5 6 12 7 8 9];            % BCH 없이
idxBch  = [1 2 10 11 13 14 15 5 9];        % BCH 사용 (비교용으로 BCH 없는 SC-Flip(|LLR|)과 SCL L=8 포함)

for f = 1:numel(files)
    T = readtable(fullfile(files(f).folder, files(f).name));
    tok = regexp(files(f).name, 'N(\d+)_R(\d+)_(\d+)', 'tokens', 'once');
    N = str2double(tok{1}); Rn = tok{2}; Rd = tok{3};
    Kmsg = round(N * str2double(Rn) / str2double(Rd));   % 메시지 비트 수 (BER 상한 계산용)
    x = T.ebn0_db; fr = T.frames;
    Lrun = 8; if ismember('L', T.Properties.VariableNames), Lrun = T.L(1); end
    nm{9} = sprintf('SCL L=%d', Lrun);
    [~, tag] = fileparts(files(f).folder);   % 폴더 이름(설정값)을 그림 제목에 표시

    Fv = {T.sc_fer, getCol(T,'bch_fer'), T.flip_fer, getCol(T,'sfs_fer'), getCol(T,'sfl_fer'), ...
          getCol(T,'sfw_fer'), getCol(T,'scl2_fer'), getCol(T,'scl4_fer'), T.scl_fer, getCol(T,'bfp_fer'), ...
          getCol(T,'bf_fer'), getCol(T,'pg_fer'), getCol(T,'bsfs_fer'), getCol(T,'bsfl_fer'), getCol(T,'bsfw_fer')};
    Bv = {T.sc_ber, getCol(T,'bch_ber'), T.flip_ber, getCol(T,'sfs_ber'), getCol(T,'sfl_ber'), ...
          getCol(T,'sfw_ber'), getCol(T,'scl2_ber'), getCol(T,'scl4_ber'), T.scl_ber, getCol(T,'bfp_ber'), ...
          getCol(T,'bf_ber'), getCol(T,'pg_ber'), getCol(T,'bsfs_ber'), getCol(T,'bsfl_ber'), getCol(T,'bsfw_ber')};
    one = ones(height(T), 1);
    Cx = {one, one, one, getCol(T,'sfs_runs'), getCol(T,'sfl_runs'), getCol(T,'sfw_runs'), 2*one, 4*one, Lrun*one, one, ...
          getCol(T,'bf_runs'), getCol(T,'pg_runs'), getCol(T,'bsfs_runs'), getCol(T,'bsfl_runs'), getCol(T,'bsfw_runs')};

    % ---- 그림 1, 1-BCH: FER / BER ----
    groups = {idxMain, '.png'; idxBch, '_bch.png'};
    for g = 1:size(groups, 1)
        idx = groups{g, 1};
        if g == 2 && all(Fv{11} < 0), continue; end            % BCH를 쓰지 않은 실행이면 건너뜀
        figure('Name', [tag ' / ' files(f).name], 'Position', [100 100 1100 460]);
        subplot(1, 2, 1);
        for c = idx, plotCurve(x, Fv{c}, fr, 1, mk{c}, col(c, :), nm{c}); end
        grid on; xlabel('E_b/N_0 (dB)'); ylabel('FER');
        title(sprintf('FER, N = %d, R = %s/%s, CRC-24', N, Rn, Rd));
        addBoundLegend();
        subplot(1, 2, 2);
        for c = idx, plotCurve(x, Bv{c}, fr, Kmsg, mk{c}, col(c, :), nm{c}); end
        grid on; xlabel('E_b/N_0 (dB)'); ylabel('BER');
        title(sprintf('BER, N = %d, R = %s/%s, CRC-24', N, Rn, Rd));
        addBoundLegend();
        sgtitle(tag, 'Interpreter', 'none');
        saveas(gcf, fullfile(files(f).folder, strrep(files(f).name, '.csv', groups{g, 2})));
    end

    % ---- 그림 3: 계산량 대비 FER (SNR 3개 선택) ----
    if ismember('sfw_runs', T.Properties.VariableNames)
        % SCL 오류가 충분히(>=20개) 관측된 SNR만 후보로, 그 중 3개를 고름
        okRows = find(T.scl_err >= 20 & T.scl_fer > 0);
        if numel(okRows) > 3
            pick = okRows(round(linspace(1, numel(okRows), 3)));
        else
            pick = okRows;
        end
        if ~isempty(pick)
            figure('Name', [tag ' / ' files(f).name ' (complexity)'], 'Position', [140 140 400*numel(pick) 420]);
            for s = 1:numel(pick)
                r = pick(s);
                subplot(1, numel(pick), s);
                for c = 1:15
                    if Fv{c}(r) <= 0 || Cx{c}(r) <= 0, continue; end   % 사용 안 함(-1) 또는 오류 0개인 점은 제외
                    loglog(Cx{c}(r), Fv{c}(r), mk{c}, 'Color', col(c, :), 'MarkerFaceColor', col(c, :), ...
                           'MarkerSize', 9, 'DisplayName', nm{c}); hold on;
                end
                grid on; xlabel('Complexity (SC runs per frame, SC = 1)'); ylabel('FER');
                title(sprintf('E_b/N_0 = %.1f dB', x(r)));
                if s == 1, legend('Location', 'southwest', 'FontSize', 6); end
            end
            sgtitle([tag ' : ' sprintf('N=%d R=%s/%s', N, Rn, Rd)], 'Interpreter', 'none');
            saveas(gcf, fullfile(files(f).folder, strrep(files(f).name, '.csv', '_cx.png')));
        end
    end

    % 예전 버전 csv(진단 열이 없음)이면 그림 2는 건너뜀
    if ~ismember('first_total', T.Properties.VariableNames)
        warning('%s: 진단 열이 없는 예전 형식 csv입니다. 최신 polar_flip_sim으로 다시 실행하세요.', files(f).name);
        continue;
    end
    % ---- 그림 2: SC 오류의 모양, 첫 오류 위치 ----
    figure('Name', [files(f).name ' (diagnostic)'], 'Position', [120 120 1000 420]);

    subplot(1, 2, 1);
    H = [T.wrong1 T.wrong2 T.wrong3_4 T.wrong5_8 T.wrong9p];
    Pr = H ./ max(sum(H, 2), 1) * 100;
    bar(x, Pr, 'stacked'); grid on;
    xlabel('E_b/N_0 (dB)'); ylabel('% of SC error frames');
    title('Wrong info bits per SC error frame');
    legend({'1 bit', '2 bits', '3-4 bits', '5-8 bits', '9+ bits'}, 'Location', 'eastoutside');
    ylim([0 100]);

    subplot(1, 2, 2);
    Ft = max(T.first_total, 1);
    bar(x, [T.first_in_start ./ Ft, T.first_in_llr ./ Ft] * 100); grid on;
    xlabel('E_b/N_0 (dB)'); ylabel('% of SC error frames'); ylim([0 100]);
    title('First wrong bit lies in candidate set');
    legend({'start-index set (d_{min} graph)', sprintf('T=%d lowest |LLR|', T.T(1))}, 'Location', 'northwest');

    sgtitle(tag, 'Interpreter', 'none');
    saveas(gcf, fullfile(files(f).folder, strrep(files(f).name, '.csv', '_diag.png')));
end

% csv에 없는 열은 -1(사용 안 함)로 채워 곡선을 그리지 않게 한다
function v = getCol(T, name)
    if ismember(name, T.Properties.VariableNames), v = T.(name);
    else, v = -ones(height(T), 1); end
end

% 오류가 관측된 점은 실선으로 잇고, 0개인 점은 상한(3/전송 비트 수)을 v 마커로 표시
% y < 0 (해당 디코더를 사용하지 않음, 예: BCH 생략)이면 그 곡선은 그리지 않는다
function plotCurve(x, y, nfr, nbits, marker, color, name)
    if all(y < 0), return; end
    ok = (y >= 0);
    zero = ok & (y == 0);
    meas = ok & (y > 0);
    semilogy(x(meas), y(meas), ['-' marker], 'Color', color, 'LineWidth', 1.4, ...
             'MarkerSize', 6, 'DisplayName', name); hold on;
    if any(zero)
        semilogy(x(zero), 3 ./ (nfr(zero) * nbits), 'v', 'Color', color, ...
                 'MarkerSize', 8, 'LineWidth', 1.3, 'HandleVisibility', 'off');
    end
end

function addBoundLegend()
    semilogy(NaN, NaN, 'vk', 'MarkerSize', 8, 'LineWidth', 1.3, ...
             'DisplayName', 'no error observed (95% upper bound)');
    legend('Location', 'southwest', 'FontSize', 7);
end
