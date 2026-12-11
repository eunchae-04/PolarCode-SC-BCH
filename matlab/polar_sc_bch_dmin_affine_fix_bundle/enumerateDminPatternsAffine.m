function P = enumerateDminPatternsAffine(N,A0,lead0,dmin,expectedCount)
%ENUMERATEDMINPATTERNSAFFINE Generate exact Polar minimum-weight Delta-u patterns.
%   P = enumerateDminPatternsAffine(N,A0,lead0,dmin,expectedCount)
%   Inputs:
%     N             Polar block length (power of two)
%     A0            zero-based Polar information positions
%     lead0         zero-based first nonzero information position
%     dmin          expected Hamming weight of Delta-u * F^(tensor log2(N))
%     expectedCount count recorded in polar_dmin.c CSV for this lead0
%   Output:
%     P             expectedCount x numel(A0) uint8 matrix. Each row is a
%                   Delta-u pattern ordered according to sorted(A0).
%
%   Method:
%     A minimum-weight output word x has support an affine r-subspace of
%     GF(2)^n, where dmin=2^r. The row-index lead0 determines the pivot set.
%     Canonical RREF parameters consist of (i) arbitrary offset bits on the
%     non-pivot coordinates and (ii) free entries at pivot p / non-pivot q
%     positions with q>p. Their number is exactly
%          2^((n-r) + inv(lead0)),
%     matching the count formula in polar_dmin.c.
%     Transform x back to Delta-u using F^(tensor n), which is self-inverse.
%
%   The function checks the C source's decreasing-set conditions and verifies
%   every returned pattern: support subset A0, first nonzero at lead0, and
%   encoded Hamming weight exactly dmin. No brute-force DFS over 2^|A0| is used.

    A0 = sort(double(A0(:).'));
    n = round(log2(N));
    if N < 2 || 2^n ~= N
        error('N must be a power of two.');
    end
    if isempty(A0) || any(A0 < 0 | A0 >= N) || numel(unique(A0)) ~= numel(A0)
        error('A0 must contain unique zero-based positions in [0,N-1].');
    end
    if ~ismember(lead0,A0)
        error('Leading index %d is not in information set.',lead0);
    end
    if dmin < 1 || 2^round(log2(dmin)) ~= dmin
        error('dmin must be a positive power of two.');
    end
    if expectedCount < 1 || fix(expectedCount) ~= expectedCount
        error('expectedCount must be a positive integer.');
    end

    infoMask = false(1,N);
    infoMask(A0+1) = true;
    assertCDecreasingSet(A0,N,infoMask);

    pivotBits = find(arrayfun(@(b) bitget(uint32(lead0),b+1) ~= 0,0:n-1));
    nonPivotBits = setdiff(0:n-1,pivotBits,'stable');
    r = numel(pivotBits);
    if 2^r ~= dmin
        error('lead0=%d has row weight 2^%d, but CSV d_min=%d.',lead0,r,dmin);
    end

    % Count free off-diagonal coefficients (pivot p, non-pivot q with q>p).
    pairs = zeros(0,2);
    for ip = 1:numel(pivotBits)
        p = pivotBits(ip);
        for iq = 1:numel(nonPivotBits)
            q = nonPivotBits(iq);
            if q > p
                pairs(end+1,:) = [p q]; %#ok<AGROW>
            end
        end
    end

    nParameters = numel(nonPivotBits) + size(pairs,1);
    formulaCount = 2^nParameters;
    if formulaCount ~= expectedCount
        error(['N=%d lead=%d: affine/RREF count formula gives %d patterns, ' ...
               'but CSV reports %d. Check A0/index convention.'], ...
               N,lead0,formulaCount,expectedCount);
    end

    P = zeros(expectedCount,numel(A0),'uint8');
    r = numel(pivotBits);
    for caseId = 0:(expectedCount-1)
        % Arbitrary affine offset on all non-pivot coordinates.
        offset = uint32(0);
        for q = 1:numel(nonPivotBits)
            if bitget(uint64(caseId),q) ~= 0
                offset = bitxor(offset,bitshift(uint32(1),nonPivotBits(q)));
            end
        end

        % Canonical direction vectors: pivot p plus chosen non-pivot q>p.
        direction = zeros(1,r,'uint32');
        for ip = 1:r
            p = pivotBits(ip);
            v = bitshift(uint32(1),p);
            for k = 1:size(pairs,1)
                parameterBit = numel(nonPivotBits) + k;
                if pairs(k,1) == p && bitget(uint64(caseId),parameterBit) ~= 0
                    v = bitxor(v,bitshift(uint32(1),pairs(k,2)));
                end
            end
            direction(ip) = v;
        end

        % Form the 2^r points in the affine support of the encoded word x.
        x = zeros(1,N,'uint8');
        for t = 0:(2^r-1)
            point = offset;
            for ip = 1:r
                if bitget(uint32(t),ip) ~= 0
                    point = bitxor(point,direction(ip));
                end
            end
            x(double(point)+1) = 1;
        end

        % F^(tensor n) is self-inverse: Delta-u = x * F^(tensor n).
        deltaU = polarTransformF2(double(x));
        nz = find(deltaU ~= 0)-1;
        if isempty(nz) || nz(1) ~= lead0
            error('Generated pattern %d has wrong first nonzero index (expected %d).', ...
                  caseId,lead0);
        end
        if any(~infoMask(nz+1))
            error('Generated pattern %d uses a frozen Polar position.',caseId);
        end
        xCheck = polarTransformF2(deltaU);
        if nnz(xCheck) ~= dmin || ~isequal(uint8(xCheck),x)
            error('Generated pattern %d does not encode to Hamming weight %d.', ...
                  caseId,dmin);
        end
        P(caseId+1,:) = uint8(deltaU(A0+1));
    end

    if size(unique(P,'rows'),1) ~= expectedCount
        error('Duplicate Delta-u patterns found for N=%d, lead=%d.',N,lead0);
    end
end

function assertCDecreasingSet(A0,N,infoMask)
% Reproduce both closure tests used by polar_dmin.c before applying its count.
    n = round(log2(N));
    for ii = 1:numel(A0)
        idx = uint32(A0(ii));
        for ell = 0:n-1
            if bitget(idx,ell+1) == 0
                added = bitor(idx,bitshift(uint32(1),ell));
                if ~infoMask(double(added)+1)
                    error('A0 violates C closure: index %d -> %d is missing.',idx,added);
                end
                for m = 0:ell-1
                    if bitget(idx,m+1) ~= 0
                        swapped = bitxor(idx,bitxor(bitshift(uint32(1),m), ...
                                                   bitshift(uint32(1),ell)));
                        if ~infoMask(double(swapped)+1)
                            error('A0 violates C swap-closure: index %d -> %d is missing.', ...
                                  idx,swapped);
                        end
                    end
                end
            end
        end
    end
end

function y = polarTransformF2(x)
% Row-vector transform y=x*F^(tensor log2(N)), F=[1 0;1 1].
    y = double(x(:).');
    N = numel(y);
    span = 1;
    while span < N
        block = 2*span;
        for st = 1:block:N
            left = st:(st+span-1);
            right = (st+span):(st+block-1);
            y(left) = mod(y(left)+y(right),2);
        end
        span = block;
    end
end
