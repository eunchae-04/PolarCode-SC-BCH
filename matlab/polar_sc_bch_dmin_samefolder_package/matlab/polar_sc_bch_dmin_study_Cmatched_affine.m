%% POLAR + BCH + CRC : SC / SC+BCH / CA-SCL(L=2,4) comparison
% -------------------------------------------------------------------------
% Research prototype for the requested experiment:
%   payload -> CRC -> (optional BCH SEC) -> Polar -> BPSK/AWGN
%   -> Polar SC/SCL -> (optional BCH SEC) -> CRC check
%
% IMPORTANT:
% 1) The exact Polar information sets used to create results-polar_dmin/*.csv
%    are NOT included in that ZIP. Supply them in polar_info_sets.mat as:
%       A256_0 / A512_0 : full BCH-Polar information sets (K=round(N*R)+24 indices)
%       A256_plain_0 / A512_plain_0 : best K-m positions for no-BCH SC/SCL
%    All indices are zero-based Polar input u positions.
%    They must use the same generator/index convention as the CSV generator.
% 2) CSV info_bit_index is interpreted as 1-based by default. This is strongly
%    suggested by 225-1=224, 417-1=416, 449-1=448, whose binary weights are 3,
%    consistent with d_min=2^3=8 for the Arikan kernel. Confirm with source code.
% 3) The encoder below uses x = u * F^(tensor m), without an extra bit-reversal
%    permutation. If your C implementation uses B_N*F^(tensor m), align the
%    convention before trusting the output. The pattern-count checks catch many
%    (but not all) convention mismatches.
% 4) BCH is implemented as a shortened binary Hamming/BCH t=1 code (SEC).
%    If the professor specified a different BCH polynomial/length, replace
%    makeSECBCH / bchEncodeSEC / bchDecodeSEC with that exact code.
% 5) CRC-8 polynomial x^8+x^2+x+1 (0x07), init=0, non-reflected, xorout=0
%    is a runnable placeholder. Replace it with your project's actual CRC.
% 6) The C source's argument CRC=24 only changes the constructed Polar K.
%    It does NOT reveal the CRC polynomial or prove the runtime CRC is CRC-24.
% 7) Minimum-weight Delta-u patterns are generated analytically by
%    enumerateDminPatternsAffine.m using the affine-subspace/RREF count in
%    polar_dmin.c; no exponential DFS over all information bits is used.
%
% Output: BLER curves for SC, SC+BCH+d_min-pattern search, CA-SCL L=2,4.
% -------------------------------------------------------------------------

clear; clc; close all;
rng(7);

%% Resolve every input/output path relative to THIS .m file.
% Expected directory layout (all entries share the same matlab folder):
%   matlab/
%     polar_sc_bch_dmin_study_Cmatched_affine.m
%     polar_info_sets.mat
%     enumerateDminPatternsAffine.m
%     verify_dmin_patterns_affine.m
%     results-polar_dmin/
%       dmin_N256_R1_3.csv
%       dmin_N512_R1_2.csv
% The script therefore does not depend on MATLAB's Current Folder (pwd).
scriptDir = fileparts(mfilename('fullpath'));
if isempty(scriptDir)
    scriptDir = pwd;
end
% Make sure the helper function beside this script is visible even when the
% script is launched from another Current Folder.
addpath(scriptDir);

%% User configuration
cfg.Nlist               = [256 512];
cfg.Rlist               = [1/3 1/2];
cfg.baseDir             = scriptDir;
cfg.csvDir              = fullfile(scriptDir, 'results-polar_dmin');
cfg.infoSetFile         = fullfile(scriptDir, 'polar_info_sets.mat');
cfg.outputCsv            = fullfile(scriptDir, 'polar_sc_bch_scl_results.csv');
cfg.cacheDir             = scriptDir;
cfg.csvIndexBase        = 1;       % CSV indices appear to be 1-based
cfg.EbN0dB              = 0:0.5:4;
cfg.numFrames           = 300;     % Raise to 1e4+ for publication-quality curves
cfg.logEveryFrames      = 25;      % Print progress every 25 frames
cfg.crcPoly             = logical([1 0 0 0 0 0 1 1 1]); % x^8+x^2+x+1
cfg.crcLen              = 8;       % PLACEHOLDER only: replace with the project's actual CRC length/polynomial
cfg.dminKExtra          = 24;      % matches polar_dmin.c default: K=round(N*R)+CRC(24)
cfg.fepMode             = 'csvAll'; % 'csvAll' or 'oracle'
cfg.savePatternCache    = true;

% Load exact information sets. Do not silently substitute a different
% reliability construction: the d_min/FEP CSV is tied to a particular set.
if ~isfile(cfg.infoSetFile)
    error(['Missing %s. Create it with A256_0 and A512_0, each containing ' ...
           'the exact zero-based information positions from your Polar C code. ' ...
           'The ZIP only has d_min/FEP indices and counts, not the full set.'], ...
           cfg.infoSetFile);
end
S = load(cfg.infoSetFile);
requiredSets = {'A256_0','A512_0','A256_plain_0','A512_plain_0'};
if ~all(isfield(S,requiredSets))
    error(['polar_info_sets.mat must contain A256_0, A512_0, ' ...
           'A256_plain_0, and A512_plain_0.']);
end

% Fail early with an actionable message if either d_min CSV is missing.
requiredCsvFiles = {'dmin_N256_R1_3.csv','dmin_N512_R1_2.csv'};
for kk = 1:numel(requiredCsvFiles)
    thisCsv = fullfile(cfg.csvDir, requiredCsvFiles{kk});
    if ~isfile(thisCsv)
        error(['Cannot find %s. Looked in: %s. ' ...
               'Expected layout: a results-polar_dmin folder beside this .m file. ' ...
               'Put the CSV files in that folder and rerun.'], ...
               requiredCsvFiles{kk}, cfg.csvDir);
    end
end
fprintf('MATLAB script folder: %s\n', scriptDir);
fprintf('Using d_min CSV folder: %s\n', cfg.csvDir);
fprintf('Using information-set file: %s\n', cfg.infoSetFile);
fprintf('[START] N configurations=%d, Eb/N0 points=%d, frames/SNR=%d\n', ...
    numel(cfg.Nlist), numel(cfg.EbN0dB), cfg.numFrames);
drawnow;

allResults = [];
for cc = 1:numel(cfg.Nlist)
    N = cfg.Nlist(cc);
    R = cfg.Rlist(cc);
    if N == 256
        A0 = double(S.A256_0(:).');
        Aplain0 = double(S.A256_plain_0(:).');
        csvName = 'dmin_N256_R1_3.csv';
    else
        A0 = double(S.A512_0(:).');
        Aplain0 = double(S.A512_plain_0(:).');
        csvName = 'dmin_N512_R1_2.csv';
    end
    A0 = sort(A0);
    result = runOneConfiguration(N, R, A0, Aplain0, fullfile(cfg.csvDir,csvName), cfg);
    if isempty(allResults)
        allResults = result;
    else
        allResults = [allResults; result]; %#ok<AGROW>
    end
end

writetable(allResults, cfg.outputCsv);
fprintf('\n[RESULT SAVED] %s\n',cfg.outputCsv);
disp(allResults);

%% Plot
figure('Color','w');
hold on; grid on;
fieldNames = {'SC','SC_BCH_dmin','SCL_L2','SCL_L4'};
labels = {'SC','SC+BCH+dmin','SCL L=2','SCL L=4'};
for cc = 1:numel(cfg.Nlist)
    N = cfg.Nlist(cc);
    rows = allResults.N == N;
    mk = {'o-','s-','^-','d-'};
    nFramesHere = allResults.NumFrames(rows);
    for mm = 1:4
        y = allResults.(fieldNames{mm});
        y = y(rows);
        yFloor = 0.5./nFramesHere;
        semilogy(allResults.EbN0dB(rows), max(y,yFloor), mk{mm}, ...
            'LineWidth',1.2, 'DisplayName',sprintf('N=%d %s',N,labels{mm}));
    end
end
xlabel('E_b/N_0 (dB)'); ylabel('BLER');
title('SC / SC+BCH+d_{min} / CA-SCL Polar decoding');
legend('Location','southwest');

%% ------------------------------------------------------------------------
function T = runOneConfiguration(N,R,A0,Aplain0,csvPath,cfg)
    configTimer = tic;
    fprintf('\n[CONFIG START] N=%d, R=%g, CSV=%s\n', N, R, csvPath);
    drawnow;
    % Match polar_dmin.c exactly: K = round(N*R) + crcExtra (default 24).
    % Here K is the Polar input-set size / shortened BCH codeword length.
    K = round(N*R) + cfg.dminKExtra;
    [H,bchM,bchK] = makeSECBCH(K);
    if numel(A0) ~= K
        error('N=%d: |A|=%d but C construction requires K=round(N*R)+%d=%d.', ...
              N,numel(A0),cfg.dminKExtra,K);
    end
    if any(A0 < 0 | A0 >= N) || numel(unique(A0)) ~= K
        error('Information set must contain K unique zero-based indices in [0,N-1].');
    end
    A0 = sort(A0(:).');
    Aplain0 = sort(Aplain0(:).');
    if numel(Aplain0) ~= bchK || any(Aplain0 < 0 | Aplain0 >= N) || ...
            numel(unique(Aplain0)) ~= bchK
        error('N=%d: Aplain must contain exactly K-m=%d unique zero-based indices.',N,bchK);
    end
    if ~all(ismember(Aplain0,A0))
        error(['N=%d: Aplain must be a subset of A. Select the K-m most reliable ' ...
               'positions from the same Polar construction.'],N);
    end

    % Parse the minimum-weight leading-row table.
    if ~isfile(csvPath), error('Cannot find d_min table: %s',csvPath); end
    D = readtable(csvPath);
    needed = {'info_bit_index','num_min_weight_codewords','d_min'};
    if ~all(ismember(needed,D.Properties.VariableNames))
        error('CSV must contain columns: info_bit_index,num_min_weight_codewords,d_min');
    end
    lead0 = double(D.info_bit_index(:).') - cfg.csvIndexBase;
    expectedCounts = double(D.num_min_weight_codewords(:).');
    dmins = double(D.d_min(:).');

    % Sanity-check the Polar row weights. For G=F^(tensor m), wt(g_i)=2^wt(i).
    rowWeights = arrayfun(@(i) 2^sum(bitget(uint32(i),1:log2(N))), A0);
    dminFromA = min(rowWeights);
    if any(dmins ~= dminFromA)
        error(['N=%d: CSV d_min=%g but this A-set gives row-weight minimum %g. ' ...
               'Likely index convention / information set / bit-reversal mismatch.'], ...
               N,dmins(1),dminFromA);
    end
    if ~all(ismember(lead0,A0))
        error('N=%d: at least one CSV leading index is not in A after index conversion.',N);
    end

    % Generate all minimum-weight Delta-u patterns using the exact structured
    % count behind polar_dmin.c. The parameter count is
    %   2^((n-r) + inv(lead)),
    % where inv(lead) counts pairs (pivot bit p, non-pivot bit q) with q>p.
    % This avoids the failed brute-force DFS over 2^|A| candidates.
    cacheName = fullfile(cfg.cacheDir, sprintf('dmin_patterns_affine_v1_N%d.mat',N));
    patternsByLead = cell(1,numel(lead0));
    if cfg.savePatternCache && isfile(cacheName)
        C = load(cacheName);
        if isfield(C,'patternsByLead') && isfield(C,'lead0Cached') && ...
                isequal(C.lead0Cached,lead0) && isfield(C,'A0Cached') && isequal(C.A0Cached,A0) && ...
                isfield(C,'dminsCached') && isequal(C.dminsCached,dmins) && ...
                isfield(C,'expectedCountsCached') && isequal(C.expectedCountsCached,expectedCounts)
            patternsByLead = C.patternsByLead;
        end
    end
    for q = 1:numel(lead0)
        if isempty(patternsByLead{q})
            fprintf('  [PATTERN ENUMERATION] N=%d, lead=%d (CSV row %d/%d), target=%d patterns\n', ...
                N, lead0(q), q, numel(lead0), expectedCounts(q));
            drawnow;
            patternTimer = tic;
            patternsByLead{q} = enumerateDminPatternsAffine( ...
                N,A0,lead0(q),dmins(q),expectedCounts(q));
            fprintf('  [PATTERN DONE] lead=%d, verified=%d patterns, elapsed=%.3f s\n', ...
                lead0(q), size(patternsByLead{q},1), toc(patternTimer));
            drawnow;
        else
            fprintf('  [PATTERN CACHE] lead=%d, loaded %d verified patterns\n', ...
                lead0(q), size(patternsByLead{q},1));
            drawnow;
        end
    end
    if cfg.savePatternCache
        lead0Cached = lead0; A0Cached = A0; dminsCached = dmins; %#ok<NASGU>
        expectedCountsCached = expectedCounts; %#ok<NASGU>
        save(cacheName,'patternsByLead','lead0Cached','A0Cached', ...
            'dminsCached','expectedCountsCached','-v7.3');
    end
    fprintf('\nN=%d R=%g, K=%d: d_min pattern counts = ',N,R,K);
    fprintf('%d ',cellfun(@(x)size(x,1),patternsByLead)); fprintf('\n');

    % A shortened binary Hamming/BCH t=1 code of length K, dimension K-m.
    crcR = cfg.crcLen;
    if numel(cfg.crcPoly)-1 ~= crcR
        error('cfg.crcLen must equal the degree of cfg.crcPoly.');
    end
    payloadLen = bchK-crcR;
    if payloadLen <= 0, error('BCH dimension is too small for selected CRC.'); end
    R_eff = payloadLen/N;
    fprintf('  BCH(%d,%d,t=1), CRC=%d, payload=%d, effective payload rate=%g\n', ...
        K,bchK,crcR,payloadLen,R_eff);
    fprintf('  [SIMULATION START] %d Eb/N0 points x %d frames\n',numel(cfg.EbN0dB),cfg.numFrames);
    drawnow;

    nSNR = numel(cfg.EbN0dB);
    err = zeros(nSNR,4);
    crcFail = zeros(nSNR,4);
    avgPatternTrials = zeros(nSNR,1);
    for is = 1:nSNR
        ebno = cfg.EbN0dB(is);
        gamma = 10^(ebno/10);
        sigma = sqrt(1/(2*R_eff*gamma));
        totalPatternTrials = 0;
        for frame = 1:cfg.numFrames
            payload = randi([0 1],1,payloadLen);
            msgCRC = crcAppendBits(payload,cfg.crcPoly);
            bchWord = bchEncodeSEC(msgCRC,H);

            % Same Polar mother information set A0 for all schemes.
            % Baseline SC/SCL carry payload+CRC in Aplain (the K-m most
            % reliable positions); the other A positions are fixed to zero.
            uPlain = zeros(1,N);
            uPlain(Aplain0+1) = msgCRC;
            uOuter = zeros(1,N);
            uOuter(A0+1) = bchWord;

            xPlain = polarEncode(uPlain);
            xOuter = polarEncode(uOuter);
            sPlain = 1-2*double(xPlain);
            sOuter = 1-2*double(xOuter);
            noise = randn(1,N);
            yPlain = sPlain + sigma*noise;
            yOuter = sOuter + sigma*noise;
            llrPlain = 2*yPlain/(sigma^2);
            llrOuter = 2*yOuter/(sigma^2);

            % Method 1: ordinary CRC-aided SC (no BCH).
            frozenPlain = true(1,N);
            frozenPlain(Aplain0+1) = false;
            uHatSC = scDecode(llrPlain,frozenPlain,-1);
            rxMsgSC = uHatSC(Aplain0+1);
            [crcOK_SC,payloadSC] = crcCheckBits(rxMsgSC,cfg.crcPoly);
            if ~crcOK_SC, crcFail(is,1)=crcFail(is,1)+1; end
            if ~isequal(payloadSC,payload), err(is,1)=err(is,1)+1; end

            % Method 2: SC -> BCH SEC -> CRC. If CRC fails, try the stored
            % d_min leading-row combinations (Delta-u patterns) and re-check.
            frozenOuter = true(1,N);
            frozenOuter(A0+1) = false;
            uHatBCH = scDecode(llrOuter,frozenOuter,-1);
            rawOuter = uHatBCH(A0+1);
            [msgHat,~,~] = bchDecodeSEC(rawOuter,H);
            [crcOK_BCH,payloadBCH] = crcCheckBits(msgHat,cfg.crcPoly);
            if ~crcOK_BCH
                found = false;
                if strcmpi(cfg.fepMode,'oracle')
                    % Genie-aided experiment: find the first wrong Polar u-bit
                    % using the known transmitted BCH codeword. This is an
                    % upper-bound benchmark, not a receiver-realizable detector.
                    wrong = find(uHatBCH(A0+1) ~= bchWord,1,'first');
                    if ~isempty(wrong)
                        actualLead = A0(wrong);
                        qTry = find(lead0 == actualLead,1,'first');
                        if ~isempty(qTry)
                            pSet = qTry;
                        else
                            pSet = [];
                        end
                    else
                        pSet = [];
                    end
                else
                    pSet = 1:numel(lead0); % CSV candidate-leading-index search
                end
                for qq = pSet
                    P = patternsByLead{qq};
                    for pp = 1:size(P,1)
                        totalPatternTrials = totalPatternTrials+1;
                        rawTry = mod(rawOuter + double(P(pp,:)),2);
                        [msgTry,~,~] = bchDecodeSEC(rawTry,H);
                        [okTry,payloadTry] = crcCheckBits(msgTry,cfg.crcPoly);
                        if okTry
                            payloadBCH = payloadTry;
                            crcOK_BCH = true;
                            found = true;
                            break;
                        end
                    end
                    if found, break; end
                end
            end
            if ~crcOK_BCH, crcFail(is,2)=crcFail(is,2)+1; end
            if ~isequal(payloadBCH,payload), err(is,2)=err(is,2)+1; end

            % Method 3/4: CRC-aided SCL with L=2 and L=4.
            [uList2,~] = sclDecode(llrPlain,frozenPlain,2);
            [payload2,crcOK2] = selectCRCPath(uList2,Aplain0,cfg.crcPoly);
            if ~crcOK2, crcFail(is,3)=crcFail(is,3)+1; end
            if ~isequal(payload2,payload), err(is,3)=err(is,3)+1; end

            [uList4,~] = sclDecode(llrPlain,frozenPlain,4);
            [payload4,crcOK4] = selectCRCPath(uList4,Aplain0,cfg.crcPoly);
            if ~crcOK4, crcFail(is,4)=crcFail(is,4)+1; end
            if ~isequal(payload4,payload), err(is,4)=err(is,4)+1; end
            if mod(frame,cfg.logEveryFrames)==0 || frame==cfg.numFrames
                fprintf('    progress N=%d Eb/N0=%4.1f dB: frame %d/%d\n', ...
                    N,ebno,frame,cfg.numFrames);
                drawnow;
            end
        end
        avgPatternTrials(is) = totalPatternTrials/cfg.numFrames;
        fprintf('  N=%d Eb/N0=%4.1f dB | BLER SC %.3g, SC+BCH %.3g, SCL2 %.3g, SCL4 %.3g\n', ...
            N,ebno,err(is,1)/cfg.numFrames,err(is,2)/cfg.numFrames, ...
            err(is,3)/cfg.numFrames,err(is,4)/cfg.numFrames);
    end

    T = table(repmat(N,nSNR,1),repmat(R,nSNR,1),cfg.EbN0dB(:), ...
        err(:,1)/cfg.numFrames,err(:,2)/cfg.numFrames, ...
        err(:,3)/cfg.numFrames,err(:,4)/cfg.numFrames, ...
        crcFail(:,1)/cfg.numFrames,crcFail(:,2)/cfg.numFrames, ...
        crcFail(:,3)/cfg.numFrames,crcFail(:,4)/cfg.numFrames, ...
        repmat(cfg.numFrames,nSNR,1),avgPatternTrials, ...
        'VariableNames',{'N','R_nominal','EbN0dB','SC','SC_BCH_dmin','SCL_L2','SCL_L4', ...
        'CRCFail_SC','CRCFail_SC_BCH','CRCFail_SCL2','CRCFail_SCL4','NumFrames','AvgDminPatternsTried'});
    fprintf('[CONFIG DONE] N=%d, elapsed=%.1f s\n',N,toc(configTimer));
    drawnow;
end

%% Polar transform x = u * F^(tensor log2(N)); no extra bit reversal.
function x = polarEncode(u)
    x = double(u(:).');
    N = numel(x);
    if N < 2 || 2^round(log2(N)) ~= N, error('Polar block length must be a power of two.'); end
    span = 1;
    while span < N
        block = 2*span;
        for st = 1:block:N
            left = st:(st+span-1);
            right = (st+span):(st+block-1);
            x(left) = mod(x(left)+x(right),2);
        end
        span = block;
    end
end

%% Recursive SC decoder. flipIndex0=-1 gives ordinary SC; otherwise force
% the opposite hard decision at that u-index and re-decode all later bits.
function uHat = scDecode(alpha,frozen,flipIndex0)
    uHat = scNode(double(alpha(:).'),logical(frozen(:).'),0,flipIndex0);
end
function u = scNode(alpha,frozen,offset,flipIndex0)
    n = numel(alpha);
    if n == 1
        if frozen(1)
            bit = 0;
        else
            bit = double(alpha(1) < 0);
            if offset == flipIndex0, bit = 1-bit; end
        end
        u = bit;
        return;
    end
    m=n/2;
    aL=alpha(1:m); aR=alpha(m+1:end);
    leftLLR=fNode(aL,aR);
    uL=scNode(leftLLR,frozen(1:m),offset,flipIndex0);
    betaL=polarEncode(uL);
    rightLLR=gNode(aL,aR,betaL);
    uR=scNode(rightLLR,frozen(m+1:end),offset+m,flipIndex0);
    u=[uL uR];
end

%% SCL decoder with exact log-likelihood path metric; simple O(N^2 L) version.
function [paths,metrics] = sclDecode(alpha,frozen,Lmax)
    N=numel(alpha);
    paths=zeros(1,N);
    metrics=0;
    for phi=0:N-1
        newPaths=zeros(0,N); newMetrics=zeros(0,1);
        for p=1:size(paths,1)
            llr=calcLeafLLR(double(alpha(:).'),paths(p,:),phi);
            if frozen(phi+1)
                bits=0;
            else
                bits=[0 1];
            end
            for b=bits
                uNew=paths(p,:); uNew(phi+1)=b;
                inc=softplus(-(1-2*b)*llr);
                newPaths(end+1,:)=uNew; %#ok<AGROW>
                newMetrics(end+1,1)=metrics(p)+inc; %#ok<AGROW>
            end
        end
        [newMetrics,ord]=sort(newMetrics,'ascend');
        keep=min(Lmax,numel(ord));
        paths=newPaths(ord(1:keep),:);
        metrics=newMetrics(1:keep);
    end
end
function out = calcLeafLLR(alpha,u,phi)
    n=numel(alpha);
    if n==1, out=alpha(1); return; end
    m=n/2;
    aL=alpha(1:m); aR=alpha(m+1:end);
    if phi < m
        out=calcLeafLLR(fNode(aL,aR),u(1:m),phi);
    else
        betaL=polarEncode(u(1:m));
        out=calcLeafLLR(gNode(aL,aR,betaL),u(m+1:end),phi-m);
    end
end
function z = fNode(a,b)
    z=sign(a).*sign(b).*min(abs(a),abs(b));
end
function z = gNode(a,b,beta)
    z=b+(1-2*double(beta)).*a;
end
function y = softplus(x)
    y=max(x,0)+log1p(exp(-abs(x)));
end

%% BCH t=1: shortened binary Hamming code represented by a parity-check matrix.
function [H,m,k] = makeSECBCH(n)
    m=ceil(log2(n+1));
    k=n-m;
    if n > 2^m-1, error('n exceeds available shortened Hamming length.'); end
    allCols=1:(2^m-1);
    unitVals=2.^(0:m-1);
    dataCols=allCols(~ismember(allCols,unitVals));
    if numel(dataCols)<k, error('Not enough unique BCH parity-check columns.'); end
    dataCols=dataCols(1:k);
    H=false(m,n);
    for rr=1:m
        H(rr,1:k)=logical(bitget(uint32(dataCols),m-rr+1));
    end
    H(:,k+1:end)=eye(m)>0;
    if rank(double(H)) ~= m, error('BCH parity-check matrix is rank deficient.'); end
end
function c = bchEncodeSEC(data,H)
    data=double(data(:));
    k=size(H,2)-size(H,1);
    if numel(data)~=k, error('BCH input length mismatch.'); end
    parity=mod(double(H(:,1:k))*data,2);
    c=[data;parity].';
end
function [data,corrected,ok] = bchDecodeSEC(received,H)
    r=double(received(:));
    if numel(r)~=size(H,2), error('BCH received length mismatch.'); end
    s=mod(double(H)*r,2);
    corrected=false; ok=true;
    if any(s)
        pos=find(all(H == logical(s),1));
        if numel(pos)==1
            r(pos)=1-r(pos);
            corrected=true;
        else
            ok=false;
            data=r(1:end-size(H,1)).';
            return;
        end
    end
    if any(mod(double(H)*r,2) ~= 0), ok=false; end
    data=r(1:end-size(H,1)).';
end

%% CRC-8: polynomial long division, no reflection, init=0, xorout=0.
function out = crcAppendBits(payload,poly)
    payload=double(payload(:).');
    r=numel(poly)-1;
    work=[payload zeros(1,r)];
    for ii=1:numel(payload)
        if work(ii) ~= 0
            work(ii:ii+r)=mod(work(ii:ii+r)+double(poly),2);
        end
    end
    crc=work(end-r+1:end);
    out=[payload crc];
end
function [ok,payload] = crcCheckBits(word,poly)
    word=double(word(:).');
    r=numel(poly)-1;
    if numel(word)<r
        ok=false; payload=[]; return;
    end
    payload=word(1:end-r);
    ok=isequal(mod(word,2),crcAppendBits(payload,poly));
end
function [payload,ok] = selectCRCPath(paths,A0,poly)
    ok=false; payload=[];
    for pp=1:size(paths,1)
        word=paths(pp,A0+1);
        [testOK,testPayload]=crcCheckBits(word,poly);
        if testOK
            ok=true; payload=testPayload; return;
        end
    end
    % No CRC-passing path: return the best-metric path (first row) so BLER is
    % measured from the actual decoded payload, not from CRC status alone.
    word=paths(1,A0+1);
    [~,payload]=crcCheckBits(word,poly);
    if isempty(payload)
        r=numel(poly)-1;
        payload=word(1:end-r);
    end
end
