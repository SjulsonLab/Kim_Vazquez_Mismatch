
function [spks, celllayer,cellid,blockset] = extract_spikeinfo(session_path, basename, isSingleUnit, isMUA)


 load(fullfile(session_path,'cellLayer_v2.mat'))

if isSingleUnit==1
    fname = fullfile(session_path,'amplifierReorderRerefHighPassAll.spikes.cellinfo.mat');
    if exist(fname)
        load(fname)
    else
        %fname = fullfile(session_path,'amplifierReorderAll.spikes.cellinfo.mat');
        fname = fullfile(session_path,[basename '.spikes.cellinfo.mat']);
        if ~exist(fname)
            fname = fullfile(session_path,'amplifier_analogin_auxiliary_int16.spikes.cellinfo.mat');
        end
        load(fname)
    end
    load(fullfile(session_path,[basename '.CellClass.cellinfo.mat']));
end
if isMUA==1
    fname = fullfile(session_path,'amplifierReorderRerefHighPassAll.mua.cellinfo.mat');
    if exist(fname)
        load(fname)
    else
        %fname = fullfile(session_path,'amplifierReorderAll.mua.cellinfo.mat');
         fname = fullfile(session_path,[basename '.mua.cellinfo.mat']);

        if ~exist(fname)
            fname = fullfile(session_path,'amplifier_analogin_auxiliary_int16.mua.cellinfo.mat');
        end
        load(fname)
    end
    load(fullfile(session_path,[basename '.muaClass.cellinfo.mat']));
end

% combine the cells
if isMUA==1 && isSingleUnit ==1
    spks = spikes;
    celllayer = ch.spk; %iscell = spks.isCell;
    celllayer = [celllayer;ch.mua];
    spks.isCell = [spikes.iscell;mua.iscell];
    cellid = [double(CellClass.pE)' ; double(muaClass.pE)'];
    blockset = [CellClass.blockset;muaClass.blockset];
    
    for jj=1:length(mua.UID)
        spks.times{jj+length(spikes.UID)}= mua.times{jj};
        spks.ts{jj+length(spikes.UID)}= mua.ts{jj};
        spks.UID(jj+length(spikes.UID))= mua.UID(jj)+length(spikes.UID);
        spks.cluID(jj+length(spikes.UID))= mua.cluID(jj);
        %cellid(jj+length(spikes.UID))= double(muaClass.pE(jj));
    end
    %iscell = spks.isCell;
elseif isSingleUnit ==1
    spks = spikes;
    celllayer = ch.spk;
    cellid = double(CellClass.pE)';
    blockset = CellClass.blockset;
    if isfield(spikes,'iscell')
        spks.isCell = spikes.iscell;
    end
    %iscell = spks.isCell;
else
    spks = mua;  celllayer = ch.mua;cellid = double(muaClass.pE)';
    %iscell = mua.isCell;
end
