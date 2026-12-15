function [R6, R2] = decode_mmn_twoOri_nested( ...
    X6, y6, X2, y2, windowDuration, k, nShuffle, alpha, significantCellsOnly, minFeat, ...
    matchPosNegCells, separateForOri, SVMfun, acc_fun, useParallel)
% Nested decoding for two orientations.
% Crucially, MMN masks are estimated only from the training trials in the
% current folds. Both orientations' training sets contribute to the masks;
% neither orientation's held-out trials are used for feature selection.
% Used by Figure1_fromSessions.
% aggregate = one mean-activity feature per trial; all = full population.
% pos/neg/mixed have equal even sizes when matchPosNegCells=true; mixed
% contains exactly half positive and half negative cells. The legacy non
% group is returned for compatibility but is not plotted in Figure 1F.
% R6/R2.audit records each fold's train/test rows and selected cell indices.

    cv6 = cvpartition(y6, 'KFold', k);
    cv2 = cvpartition(y2, 'KFold', k);
    R6 = initialize_decode_result(k, nShuffle);
    R2 = initialize_decode_result(k, nShuffle);

    for f = 1:k
        tr6 = training(cv6,f); ts6 = test(cv6,f);
        tr2 = training(cv2,f); ts2 = test(cv2,f);

        if separateForOri
            [~, ~, noneMask, ~, pos6, neg6, pos2, neg2] = ...
                mmn_masks_Ori(X6(tr6,:), y6(tr6), ...
                              X2(tr2,:), y2(tr2), alpha, significantCellsOnly);
        else
            [posMask, negMask, noneMask] = ...
                mmn_masks_twoOri(X6(tr6,:), y6(tr6), ...
                                 X2(tr2,:), y2(tr2), alpha, significantCellsOnly);
            pos6 = posMask; neg6 = negMask;
            pos2 = posMask; neg2 = negMask;
        end

        all6 = true(1,size(X6,2));
        all2 = true(1,size(X2,2));
        non6 = noneMask;
        non2 = noneMask;

        % Use the same even number of cells for positive, negative, and mixed
        % populations. Mixed contains exactly 50% positive and 50% negative.
        posPool6 = pos6; negPool6 = neg6;
        posPool2 = pos2; negPool2 = neg2;
        if matchPosNegCells
            [pos6, neg6, mixed6] = match_pos_neg_masks(pos6, neg6);
            [pos2, neg2, mixed2] = match_pos_neg_masks(pos2, neg2);
        else
            mixed6 = pos6 | neg6;
            mixed2 = pos2 | neg2;
        end

        R6 = decode_fold_set(R6, f, X6, y6, tr6, ts6, ...
            all6, pos6, neg6, mixed6, non6, windowDuration, minFeat, ...
            nShuffle, SVMfun, acc_fun, useParallel);
        R2 = decode_fold_set(R2, f, X2, y2, tr2, ts2, ...
            all2, pos2, neg2, mixed2, non2, windowDuration, minFeat, ...
            nShuffle, SVMfun, acc_fun, useParallel);
        R6.audit{f} = fold_audit(tr6,ts6,posPool6,negPool6,pos6,neg6,mixed6);
        R2.audit{f} = fold_audit(tr2,ts2,posPool2,negPool2,pos2,neg2,mixed2);
    end
end

function R = initialize_decode_result(k, nShuffle)
    names = {'aggregate','all','pos','neg','mixed','non'};
    for i = 1:numel(names)
        nm = names{i};
        R.(nm) = nan(1,k);
        R.([nm '_sh']) = nan(k,nShuffle);
    end
    R.n.all = nan(1,k);
    R.n.pos = nan(1,k);
    R.n.neg = nan(1,k);
    R.n.mixed = nan(1,k);
    R.n.non = nan(1,k);
    R.audit = cell(k,1);
end

function R = decode_fold_set(R, f, X, y, tr, ts, ...
    allMask, posMask, negMask, mixedMask, nonMask, windowDuration, minFeat, ...
    nShuffle, SVMfun, acc_fun, useParallel)

    % Aggregate activity is calculated separately within each trial and
    % therefore does not require response-based feature selection.
    Xaggregate = mean(X,2,'omitnan') ./ windowDuration;
    masks = {true(1,1), allMask, posMask, negMask, mixedMask, nonMask};
    data = {Xaggregate, X, X, X, X, X};
    names = {'aggregate','all','pos','neg','mixed','non'};
    minima = [1 minFeat minFeat minFeat minFeat minFeat];

    for i = 1:numel(names)
        [a, ash] = decode_one_fold(data{i}, y, tr, ts, masks{i}, ...
            minima(i), nShuffle, SVMfun, acc_fun, useParallel);
        R.(names{i})(f) = a;
        R.([names{i} '_sh'])(f,:) = ash;
    end

    R.n.all(f) = sum(allMask);
    R.n.pos(f) = sum(posMask);
    R.n.neg(f) = sum(negMask);
    R.n.mixed(f) = sum(mixedMask);
    R.n.non(f) = sum(nonMask);
end

function [acc, accSh] = decode_one_fold( ...
    X, y, tr, ts, featMask, minFeat, nShuffle, SVMfun, acc_fun, useParallel)

    acc = nan;
    accSh = nan(1,nShuffle);
    if sum(featMask) < minFeat || numel(unique(y(tr))) < 2
        return;
    end

    Xtr = X(tr,featMask);
    Xts = X(ts,featMask);
    ytr = y(tr);
    yts = y(ts);

    mu = mean(Xtr,1,'omitnan');
    sd = std(Xtr,0,1,'omitnan');
    sd(~isfinite(sd) | sd == 0) = 1;
    Xtr = (Xtr-mu)./sd;
    Xts = (Xts-mu)./sd;

    acc = acc_fun(yts, SVMfun(Xtr,ytr,Xts));
    if useParallel
        parfor s = 1:nShuffle
            ys = ytr(randperm(numel(ytr)));
            accSh(s) = acc_fun(yts, SVMfun(Xtr,ys,Xts));
        end
    else
        for s = 1:nShuffle
            ys = ytr(randperm(numel(ytr)));
            accSh(s) = acc_fun(yts, SVMfun(Xtr,ys,Xts));
        end
    end
end

function [posMask, negMask, mixedMask] = match_pos_neg_masks(posMask, negMask)
% Make positive, negative, and 50/50 mixed populations equally sized.
% The common size is forced to be even so the mixed population can contain
% exactly half positive and half negative cells.
    nAvailable = min(sum(posMask), sum(negMask));
    nEven = 2 * floor(nAvailable / 2);

    posPool = posMask;
    negPool = negMask;

    % Pure-sign populations each contain nEven cells.
    posMask = subsample_existing_mask(posPool, nEven);
    negMask = subsample_existing_mask(negPool, nEven);

    % Mixed population contains nEven/2 cells drawn independently from each
    % original sign pool, for nEven cells total.
    mixedPosMask = subsample_existing_mask(posPool, nEven / 2);
    mixedNegMask = subsample_existing_mask(negPool, nEven / 2);
    mixedMask = mixedPosMask | mixedNegMask;
end

function [posMask, negMask, noneMask, mixMask] = ...
    mmn_masks_twoOri(Xm, ym, Xo, yo, alpha, significantCellsOnly)
% In significant-only mode, a cell is selected when significant in either
% orientation; opposite significant signs are labeled mixed. In all-valid
% mode, cells are split by the across-orientation mean training-set D-S sign.

    if ~significantCellsOnly
        % Classify every valid feature using its mean training-set D-S
        % difference across the two orientations. Thus all nonzero valid
        % units enter either the positive or negative population.
        diffM = mean(Xm(ym==1,:),1,'omitnan') - mean(Xm(ym==0,:),1,'omitnan');
        diffO = mean(Xo(yo==1,:),1,'omitnan') - mean(Xo(yo==0,:),1,'omitnan');
        meanDiff = mean([diffM; diffO],1,'omitnan');
        valid = isfinite(meanDiff);
        posMask = valid & meanDiff > 0;
        negMask = valid & meanDiff < 0;
        noneMask = valid & meanDiff == 0;
        mixMask = false(size(valid));
        return;
    end

    [sigPosM, sigNegM] = mmn_sig_sign(Xm, ym, alpha, true);
    [sigPosO, sigNegO] = mmn_sig_sign(Xo, yo, alpha, true);

    mixMask = (sigPosM & sigNegO) | (sigNegM & sigPosO);

    posMask = (sigPosM | sigPosO) & ~mixMask;
    negMask = (sigNegM | sigNegO) & ~mixMask;

    anySig = sigPosM | sigNegM | sigPosO | sigNegO;
    noneMask = ~anySig;
end

function [posMask, negMask, noneMask, mixMask, ...
          posMaskM, negMaskM, posMaskO, negMaskO] = ...
    mmn_masks_Ori(Xm, ym, Xo, yo, alpha, significantCellsOnly)
% Orientation-specific MMN masks plus combined masks.

    [sigPosM, sigNegM] = mmn_sig_sign(Xm, ym, alpha, significantCellsOnly);
    [sigPosO, sigNegO] = mmn_sig_sign(Xo, yo, alpha, significantCellsOnly);

    mixMask = (sigPosM & sigNegO) | (sigNegM & sigPosO);

    posMask = (sigPosM | sigPosO) & ~mixMask;
    negMask = (sigNegM | sigNegO) & ~mixMask;

    anySig = sigPosM | sigNegM | sigPosO | sigNegO;
    noneMask = ~anySig;

    posMaskM = sigPosM;
    negMaskM = sigNegM;
    posMaskO = sigPosO;
    negMaskO = sigNegO;
end

function [sigPos, sigNeg] = mmn_sig_sign(X, y, alpha, significantCellsOnly)
% Per-cell Welch t-test of deviant versus standard/control activity.

    dev = y == 1;
    stdTrials = y == 0;

    p = size(X,2);
    sigPos = false(1,p);
    sigNeg = false(1,p);

    if sum(dev) < 2 || sum(stdTrials) < 2
        return;
    end

    mu_dev = mean(X(dev,:), 1, 'omitnan');
    mu_std = mean(X(stdTrials,:), 1, 'omitnan');
    diffDS = mu_dev - mu_std;

    pvals = nan(1,p);
    for j = 1:p
        [~, pvals(j)] = ttest2( ...
            X(dev,j), X(stdTrials,j), 'Vartype', 'unequal');
    end

    if significantCellsOnly
        significant = pvals < alpha;
    else
        significant = isfinite(diffDS);
    end
    sigPos = significant & diffDS > 0;
    sigNeg = significant & diffDS < 0;
end

function newMask = subsample_existing_mask(oldMask, nToSelect)
% Randomly subsample features already selected by oldMask.

    available = find(oldMask);
    nToSelect = min(nToSelect, numel(available));
    newMask = false(size(oldMask));

    if nToSelect > 0
        selected = available(randperm(numel(available), nToSelect));
        newMask(selected) = true;
    end
end


function audit = fold_audit(trainRows,testRows,posPool,negPool,pos,neg,mixed)
    audit.trainRows = find(trainRows);
    audit.testRows = find(testRows);
    audit.positivePool = find(posPool);
    audit.negativePool = find(negPool);
    audit.positiveUnits = find(pos);
    audit.negativeUnits = find(neg);
    audit.mixedPositiveUnits = find(mixed & posPool);
    audit.mixedNegativeUnits = find(mixed & negPool);
end
