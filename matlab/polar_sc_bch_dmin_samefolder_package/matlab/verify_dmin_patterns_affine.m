%% Verify exact minimum-weight Delta-u pattern enumeration from polar_dmin.csv
clear; clc;
% Expected layout: this script, polar_info_sets.mat, and results-polar_dmin
% are all directly inside the same matlab folder.
scriptDir = fileparts(mfilename('fullpath'));
if isempty(scriptDir), scriptDir = pwd; end
addpath(scriptDir);
matFile = fullfile(scriptDir,'polar_info_sets.mat');
if ~isfile(matFile), error('Missing information-set file: %s',matFile); end
S = load(matFile);
csvDir = fullfile(scriptDir,'results-polar_dmin');
if ~isfolder(csvDir)
    error('Expected CSV folder beside this script: %s',csvDir);
end
cases = {256,'A256_0','dmin_N256_R1_3.csv'; ...
         512,'A512_0','dmin_N512_R1_2.csv'};
for c = 1:size(cases,1)
    N = cases{c,1};
    tmpA = S.(cases{c,2});
    A0 = double(tmpA(:).');
    D = readtable(fullfile(csvDir,cases{c,3}));
    fprintf('\nVERIFY N=%d, |A|=%d\n',N,numel(A0));
    for q = 1:height(D)
        lead0 = double(D.info_bit_index(q))-1;
        cnt = double(D.num_min_weight_codewords(q));
        dmin = double(D.d_min(q));
        P = enumerateDminPatternsAffine(N,A0,lead0,dmin,cnt);
        fprintf('  lead=%d (CSV=%d): patterns=%d, d_min=%d : PASS\n', ...
                lead0,D.info_bit_index(q),size(P,1),dmin);
    end
end
fprintf('\nAll CSV minimum-weight pattern counts and Polar weights verified.\n');
fprintf('Verified folder: %s\n',scriptDir);
