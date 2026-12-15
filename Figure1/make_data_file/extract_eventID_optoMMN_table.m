
function eventID= extract_eventID_optoMMN_table(stimOnset, stimID,blockOnset, blockOffset,optoStim, stimLaser)

eventID =[];
%non opto interval
%[noOptoPeriods,~] = SubtractIntervals([blockOnset(3), blockOffset(end)],optoStim.periods);

stimOnsetBlock2 = [];
stimOnsetBlock6 = [];
stimOnsetBlock_ori=[];
for ii=1:length(blockOnset)-2
    stimOnsetBlock{ii}(:,1) = stimOnset(stimOnset>blockOnset(2+ii) & stimOnset <blockOffset(2+ii));
    stimOnsetBlock{ii}(:,2) = stimID(stimOnset>blockOnset(2+ii) & stimOnset <blockOffset(2+ii));
    if sum(stimOnsetBlock{ii}(:,2)==2)> sum(stimOnsetBlock{ii}(:,2)==6)*2
        stddevid(ii,:) = [2,6]; stimOnsetBlock2 = [stimOnsetBlock2;stimOnsetBlock{ii}];
    elseif sum(stimOnsetBlock{ii}(:,2)==2)*2 < sum(stimOnsetBlock{ii}(:,2)==6)
        stddevid(ii,:) = [6,2]; stimOnsetBlock6 = [stimOnsetBlock6;stimOnsetBlock{ii}];
    else
        stddevid(ii,:) = [0,0]; stimOnsetBlock_ori = [stimOnsetBlock_ori;stimOnsetBlock{ii}];
    end
end
stimOnsetBlock2(:,3) = 1;
stimOnsetBlock6(:,3) = 2;
stimOnsetBlock2(:,4) =nan;
stimOnsetBlock6(:,4) =nan;
%stimOnsetBlock2(:,5) = nan;
%stimOnsetBlock6(:,5) = nan;

stimOnsetBlock_ori(:,3) = 0;
stimOnsetBlock_ori(:,4) = 0;
%stimOnsetBlock_ori(:,5) = nan;

icum1 = 0; icum2=0;
for ii=1:size(stimOnsetBlock2,1)
    if stimOnsetBlock2(ii,2)==2
        icum1 = icum1+1;
    else
        icum1 =0;
    end
    stimOnsetBlock2(ii,4) = icum1;
end
for ii=1:size(stimOnsetBlock6,1)
    if stimOnsetBlock6(ii,2)==6
        icum2 = icum2+1;
    else
        icum2 =0;
    end
    stimOnsetBlock6(ii,4) = icum2;
end


% rowd= find(stimOnsetBlock2(:,2)==6);
% [status,interval,index] = InIntervals(stimOnsetBlock2(rowd,1),optoStim.periods);
% stimOnsetBlock2(rowd,5) = status;
%
% rowd= find(stimOnsetBlock6(:,2)==2);
% [status,interval,index] = InIntervals(stimOnsetBlock6(rowd,1),optoStim.periods);
% stimOnsetBlock6(rowd,5) = status;



stimOnsetBlock = [stimOnsetBlock2;stimOnsetBlock6;stimOnsetBlock_ori];
[~,I]= sort(stimOnsetBlock(:,1));
stimOnsetBlock = stimOnsetBlock(I,:);
if ~isempty(optoStim)
    [status,~,~] = InIntervals(stimOnsetBlock(:,1),optoStim.periods);
    if sum(status - stimLaser) ~=0
        warning('check the opto')
        status = stimLaser;
    end
else
    status = stimLaser;
end


stimID= stimOnsetBlock(:,2);
stim_on = stimOnsetBlock(:,1);
standard_rep = stimOnsetBlock(:,4);
blocktype= stimOnsetBlock(:,3);
opto= status;
deviant = stimOnsetBlock(:,4)==0 & stimOnsetBlock(:,3)>0;

blockID= blocktype*0;
n_mmn = 768; n_ori = 640;
blockID(1:n_mmn,1) = 1;
blockID(n_mmn+1:n_mmn*2,1) = 2;
blockID(n_mmn*2+1:n_mmn*2+n_ori,1) = 3;
blockID(n_mmn*2+n_ori+1:n_mmn*3+n_ori,1) = 4;
blockID(n_mmn*3+n_ori+1:n_mmn*4+n_ori,1) = 5;
blockID(n_mmn*4+n_ori+1:n_mmn*4+n_ori*2,1) = 6;
blockID(n_mmn*4+n_ori*2+1:n_mmn*5+n_ori*2,1) = 7;
blockID(n_mmn*5+n_ori*2+1:n_mmn*6+n_ori*2,1) = 8;
blockID(n_mmn*6+n_ori*2+1:n_mmn*6+n_ori*3,1) = 9;


eventID = table(stimID, stim_on, standard_rep, blocktype, opto, deviant, blockID);


