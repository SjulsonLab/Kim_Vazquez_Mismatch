function results = figure1_analyze_sessions(analysis,basepath,outdir,varargin)
repo=fileparts(fileparts(mfilename('fullpath')));
if isempty(basepath), basepath=fullfile(fileparts(repo),'data'); end
if isempty(outdir), outdir=fullfile(repo,'Figure1_results'); end
assemble=strcmp(analysis,'all');
if ~assemble && ~(is_path(basepath) && isfolder(basepath))
    results=load_panel_results(basepath,varargin{:});
    return;
end
firingRatesOnly=strcmp(analysis,'firingRates');
p=inputParser;
addParameter(p,'conditionNumber',5,@(x)isscalar(x)&&any(x==[5 15]));
addParameter(p,'timewin',[0 0.5],@(x)isnumeric(x)&&numel(x)==2&&all(isfinite(x))&&x(2)>x(1));
addParameter(p,'minAccuracyIndex',0.125,@(x)isempty(x)||(isnumeric(x)&&isscalar(x)&&isfinite(x)));
addParameter(p,'sessionNames',{},@(x)iscellstr(x)||isstring(x));
addParameter(p,'animalSex','',@(x)any(strcmp(x,{'','male','female','mixed'})));
addParameter(p,'rngSeed',1,@(x)isnumeric(x)&&isscalar(x)&&isfinite(x)&&x>=0&&x==fix(x));
if assemble || firingRatesOnly
    addParameter(p,'minFRCells',2,@positive_integer);
    addParameter(p,'frMatchOptoTrials',true,@logical_scalar);
end
if ~firingRatesOnly
    addParameter(p,'minCells',50,@positive_integer);
    addParameter(p,'decoderOptions',{},@iscell);
end
if assemble
    addParameter(p,'decoderFile','auto',@(x)ischar(x)||(isstring(x)&&isscalar(x)));
    addParameter(p,'recomputeDecoder',false,@logical_scalar);
    addParameter(p,'unitTable',table(),@istable);
    addParameter(p,'decoderData',struct(),@(x)isstruct(x)&&isscalar(x));
    addParameter(p,'matchPanelSessions',false,@logical_scalar);
    addParameter(p,'makeFig',true,@logical_scalar);
    addParameter(p,'visible','on',@(x)any(strcmp(x,{'on','off'})));
    addParameter(p,'saveFig',true,@logical_scalar);
    addParameter(p,'saveResults',true,@logical_scalar);
end
parse(p,varargin{:}); prm=p.Results;
if ~firingRatesOnly, cfg=decoder_config(prm); end
oldPath=path; pathCleanup=onCleanup(@()path(oldPath));
oldRng=rng; rngCleanup=onCleanup(@()rng(oldRng));
oldFolder=pwd; folderCleanup=onCleanup(@()cd(oldFolder));
addpath(repo,fullfile(repo,'make_data_file'),fullfile(repo,'decoding'));
rng(prm.rngSeed,'twister');
results.params=prm;
if assemble
    results.params.unitTable=table();
    results.params.decoderData=struct();
end
results.basepath=char(basepath); results.outdir=char(outdir);
results.metadata.animalSex=prm.animalSex;
results.metadata.animalIDMethod='Session-name prefix before -day or _day; verify against animal log';

if firingRatesOnly
    [units,sessionSummary,frDiagnostics]=firing_rate_tables(basepath,prm);
    if ~isempty(prm.sessionNames)
        selected=panel_session_names(prm.sessionNames,sessionSummary.Session);
        [units,sessionSummary]=subset_fr(units,sessionSummary,selected);
    end
    results=add_firing_rate_results(results,units,sessionSummary,frDiagnostics);
    results.stats.unit='session';
    return;
end
if ~assemble
    decoder=compute_decoder(basepath,cfg);
    if ~isempty(prm.sessionNames)
        selected=panel_session_names(prm.sessionNames,decoder.Session_name);
        decoder=subset_decoder(decoder,selected);
    end
    results=add_decoder_results(results,decoder,summarize_decoder(decoder),'fresh nested decoding');
    results.stats.unit='session';
    return;
end

if prm.saveResults||(prm.makeFig&&prm.saveFig)
    if ~exist(outdir,'dir'), mkdir(outdir); end
end
[units,sessionSummary,frDiagnostics]=firing_rate_tables(basepath,prm);
[decoder,decoderSource]=obtain_decoder(basepath,outdir,prm,cfg);
decoderSummary=summarize_decoder(decoder);
[units,sessionSummary,decoder,decoderSummary,cohort]=select_cohort( ...
    units,sessionSummary,decoder,decoderSummary,prm);
results.metadata.cohort=cohort;
results=add_firing_rate_results(results,units,sessionSummary,frDiagnostics);
results=add_decoder_results(results,decoder,decoderSummary,decoderSource);
results.stats.unit='session';
results.stats.note=['Two-sided paired t-tests across sessions; Holm correction separately for D, ' ...
    'F versus shuffle, and F pairwise comparisons. Sessions from the same animal are not modeled as repeated measures. ' ...
    'C and E describe unit-orientation cases.'];
results.notes=['FR and decoder inclusion follow their original scripts before the final cohort selection. ' ...
    'matchPanelSessions=true restricts both to their shared sessions; sessionNames can freeze an explicit cohort. ' ...
    'Positive/negative/mixed decoder populations have equal even cell counts within each fold; ' ...
    'the full and average-activity conditions use all eligible cells.'];
results.fig=[]; results.axes=struct(); results.resultFile='';
if prm.makeFig, [results.fig,results.axes]=plot_Figure1(results); end
if prm.saveResults
    results.resultFile=fullfile(outdir,'Figure1_results.mat');
    fig=results.fig; ax=results.axes;
    results.fig=[]; results.axes=struct();
    save(results.resultFile,'results','-v7.3');
    results.fig=fig; results.axes=ax;
    writetable(results.unitTable,fullfile(outdir,'Figure1_unit_rates_Hz.csv'));
    writetable(results.sessionSummary,fullfile(outdir,'Figure1_session_FR.csv'));
    writetable(results.decoderSummary,fullfile(outdir,'Figure1_session_decoding.csv'));
    writetable(results.stats.D,fullfile(outdir,'Figure1_D_statistics.csv'));
    writetable(results.stats.FvsShuffle,fullfile(outdir,'Figure1_F_vs_shuffle_statistics.csv'));
    writetable(results.stats.Fpairwise,fullfile(outdir,'Figure1_F_pairwise_statistics.csv'));
    if ~isempty(results.diagnostics.FR)
        writetable(results.diagnostics.FR,fullfile(outdir,'Figure1_FR_diagnostics.csv'));
    end
end
fprintf('Figure 1: %d FR sessions; %d decoding sessions. Decoder: %s\n', ...
    height(sessionSummary),height(decoderSummary),decoderSource);
end

function results=load_panel_results(source,varargin)
if ~isempty(varargin)
    error('Fig1:PanelResults','Analysis options require a session data directory.');
end
if isstruct(source) && isscalar(source)
    results=source;
    return;
end
if ~is_path(source)
    error('Fig1:PanelResults','Pass a session data directory, results struct, or results MAT file.');
end
if ~isfile(source)
    error('Fig1:PanelResults','Cannot find %s. Pass the directory containing the session data.',source);
end
saved=load(source,'results');
if ~isfield(saved,'results') || ~isstruct(saved.results) || ~isscalar(saved.results)
    error('Fig1:PanelResults','The MAT file must contain a Figure 1 results struct.');
end
results=saved.results;
end

function tf=is_path(value)
tf=(ischar(value) && isrow(value)) || (isstring(value) && isscalar(value));
end

function [units,summary,diagnostics]=firing_rate_tables(basepath,prm)
if ~isfield(prm,'unitTable') || isempty(prm.unitTable)
    [units,diagnostics]=collect_fr(basepath,prm);
else
    units=prm.unitTable;
    diagnostics=table();
end
units=validate_units(units);
[units,summary]=summarize_fr(units,prm.minFRCells);
if isempty(summary)
    error('Fig1:NoFRSessions','No sessions have enough neurons with valid S/C/D responses.');
end
end

function results=add_firing_rate_results(results,units,summary,diagnostics)
units.AnimalID=infer_animal_ids(units.Session);
summary.AnimalID=infer_animal_ids(summary.Session);
if ~isempty(diagnostics)
    excluded=diagnostics.Used&~ismember(diagnostics.Session,summary.Session);
    diagnostics.Used(excluded)=false;
    diagnostics.Reason(excluded)="outside selected cohort";
end
results.unitTable=units;
results.sessionSummary=summary;
results.diagnostics.FR=diagnostics;
results.stats.D=paired_statistics([summary.MeanS summary.MeanC summary.MeanD], ...
    {'S','C','D'},[1 2;2 3;1 3]);
end

function results=add_decoder_results(results,decoder,summary,source)
summary.AnimalID=infer_animal_ids(summary.Session);
results.decoderData=decoder;
results.decoderSummary=summary;
results.decoderSource=source;
results.diagnostics.Decoder=table();
if isfield(decoder,'diagnostics'), results.diagnostics.Decoder=decoder.diagnostics; end
names={'Average activity','Full population','MMN positive','MMN negative','50/50 mix'};
index=summary{:,{'IndexAggregate','IndexFull','IndexPositive','IndexNegative','IndexMixed'}};
results.stats.FvsShuffle=zero_statistics(index,names);
results.stats.Fpairwise=paired_statistics(index,names,nchoosek(1:5,2));
end

function selected=panel_session_names(requested,available)
selected=string(requested(:));
if numel(unique(selected))~=numel(selected)
    error('Fig1:Cohort','sessionNames must contain unique session identities.');
end
missing=selected(~ismember(selected,string(available)));
if ~isempty(missing)
    error('Fig1:CohortMissing','Requested sessions lack panel results: %s.',strjoin(cellstr(missing),', '));
end
end

function [units,summary]=subset_fr(units,summary,selected)
[~,rows]=ismember(selected,summary.Session);
summary=summary(rows,:);
units=units(ismember(units.Session,selected),:);
end

function [units,fr,decoder,de,cohort]=select_cohort(units,fr,decoder,de,prm)
cohort.FRBefore=fr.Session; cohort.DecoderBefore=de.Session;
requested=string(prm.sessionNames(:));
if numel(unique(requested))~=numel(requested)
    error('Fig1:Cohort','sessionNames must contain unique session identities.');
end
if ~isempty(requested)
    missing=requested(~ismember(requested,fr.Session)|~ismember(requested,de.Session));
    if ~isempty(missing)
        error('Fig1:CohortMissing','Requested sessions lack FR or decoder results: %s.',strjoin(cellstr(missing),', '));
    end
    selected=requested;
    cohort.mode='Explicit author-selected session list';
elseif prm.matchPanelSessions
    selected=fr.Session(ismember(fr.Session,de.Session));
    if isempty(selected), error('Fig1:Cohort','No sessions have both FR and decoder results.'); end
    cohort.mode='Intersection of FR and decoder sessions';
else
    selected=string.empty(0,1);
    cohort.mode='Separate FR and decoder cohorts';
end
if ~isempty(selected)
    [units,fr]=subset_fr(units,fr,selected);
    decoder=subset_decoder(decoder,selected);
    de=summarize_decoder(decoder);
end
cohort.FRExcluded=setdiff(cohort.FRBefore,fr.Session,'stable');
cohort.DecoderExcluded=setdiff(cohort.DecoderBefore,de.Session,'stable');
cohort.FRSessions=fr.Session; cohort.DecoderSessions=de.Session;
cohort.animalIDs=unique(infer_animal_ids([fr.Session;de.Session]),'stable');
cohort.nAnimals=numel(cohort.animalIDs);
cohort.nFRSessions=height(fr); cohort.nDecoderSessions=height(de);
cohort.nFRAnimals=numel(unique(infer_animal_ids(fr.Session)));
cohort.nDecoderAnimals=numel(unique(infer_animal_ids(de.Session)));
end

function S=subset_decoder(S,selected)
names=string(S.Session_name(:)); [~,idx]=ismember(selected,names);
rows=reshape([2*idx'-1;2*idx'],[],1);
fields=fieldnames(S);
for i=1:numel(fields)
    field=fields{i};
    if (startsWith(field,'Full_accuracy_')||startsWith(field,'Accuracy_r_'))&&size(S.(field),1)==2*numel(names)
        S.(field)=S.(field)(rows,:);
    end
end
if isfield(S,'N_array')
    fields=fieldnames(S.N_array);
    for i=1:numel(fields)
        field=fields{i};
        if size(S.N_array.(field),1)==2*numel(names), S.N_array.(field)=S.N_array.(field)(rows,:); end
    end
end
S.Session_name=S.Session_name(idx);
if isfield(S,'Session_index')&&numel(S.Session_index)==numel(names), S.Session_index=S.Session_index(idx); end
if isfield(S,'diagnostics')&&istable(S.diagnostics)&&all(ismember({'Session','Used','Reason'},S.diagnostics.Properties.VariableNames))
    excluded=S.diagnostics.Used&~ismember(string(S.diagnostics.Session),selected);
    S.diagnostics.Used(excluded)=false; S.diagnostics.Reason(excluded)="outside selected cohort";
end
end

function ids=infer_animal_ids(sessions)
ids=string(sessions(:));
for i=1:numel(ids)
    token=regexp(char(ids(i)),'(?i)^(.+?)[_-]day','tokens','once');
    if ~isempty(token), ids(i)=string(token{1}); end
end
end

function cfg=decoder_config(prm)
cfg=struct('condition_number',prm.conditionNumber,'twin',prm.timewin(:)', ...
    'minFR_Hz',0.1,'minCells',prm.minCells,'matchPosNegCells',true, ...
    'isSeparateForori',false,'alphaDD',0.025,'significantCellsOnly',false, ...
    'minN',5,'bin5min_sec',300,'maxZeroBinFrac',0.20, ...
    'indexThresh',prm.minAccuracyIndex,'nrep',10,'nFolds',5,'nShuffle',100,'useParallel',false, ...
    'rngSeed',prm.rngSeed);
opts=prm.decoderOptions;
if mod(numel(opts),2), error('Fig1:DecoderOptions','decoderOptions must contain name/value pairs.'); end
allowed={'minFR_Hz','alphaDD','significantCellsOnly','minN', ...
    'bin5min_sec','maxZeroBinFrac','nrep','nFolds','nShuffle','useParallel'};
for i=1:2:numel(opts)
    name=char(opts{i}); match=find(strcmpi(name,allowed),1);
    if isempty(match), error('Fig1:DecoderOptions','Unsupported decoder option: %s.',name); end
    cfg.(allowed{match})=opts{i+1};
end
ints={'minN','nrep','nFolds','nShuffle'};
for i=1:numel(ints)
    if ~positive_integer(cfg.(ints{i})), error('Fig1:DecoderOptions','%s must be a positive integer.',ints{i}); end
end
if cfg.nFolds<2, error('Fig1:DecoderOptions','nFolds must be at least two.'); end
if ~logical_scalar(cfg.useParallel)||~logical_scalar(cfg.significantCellsOnly)
    error('Fig1:DecoderOptions','useParallel and significantCellsOnly must be logical scalars.');
end
if ~isscalar(cfg.minFR_Hz)||~isfinite(cfg.minFR_Hz)||cfg.minFR_Hz<0|| ...
        ~isscalar(cfg.alphaDD)||~isfinite(cfg.alphaDD)||cfg.alphaDD<=0||cfg.alphaDD>=1|| ...
        ~isscalar(cfg.bin5min_sec)||~isfinite(cfg.bin5min_sec)||cfg.bin5min_sec<=0|| ...
        ~isscalar(cfg.maxZeroBinFrac)||~isfinite(cfg.maxZeroBinFrac)||cfg.maxZeroBinFrac<=0||cfg.maxZeroBinFrac>1
    error('Fig1:DecoderOptions','Invalid firing-rate, alpha, stationarity-bin, or zero-bin threshold.');
end
end

function sessions=find_sessions(basepath,condition)
experiments=dir(fullfile(basepath,sprintf('%02d*',condition)));
experiments=experiments([experiments.isdir]);
if isempty(experiments), error('Fig1:Experiment','No experiment folder for condition %d under %s.',condition,basepath); end
if numel(experiments)>1, error('Fig1:Experiment','Multiple experiment folders match condition %d; use a root containing one match.',condition); end
sessions=dir(fullfile(experiments(1).folder,experiments(1).name,'*day*'));
sessions=sessions([sessions.isdir]);
[~,order]=sort({sessions.name}); sessions=sessions(order);
end

function [T,diagnostics]=collect_fr(basepath,prm)
sessions=find_sessions(basepath,prm.conditionNumber);
tables=cell(0,1); reasons=strings(numel(sessions),1); used=false(numel(sessions),1);
for is=1:numel(sessions)
    name=sessions(is).name; folder=fullfile(sessions(is).folder,name);
    try
        accuracy_index(folder,prm.minAccuracyIndex);
        stim=load(fullfile(folder,'stim_v2.mat'),'blockOnset','blockOffset');
        events=load_events(folder,true);
        [spikes,layers,~,blockset]=extract_spikeinfo(folder,name,1,1);
        if ~isfield(spikes,'isCell'), error('Fig1:SpikeFields','Missing isCell flag.'); end
        onset=events.stim_on(:); layers=layers(:);
        keep=find(layers<7&spikes.isCell(:)==1);
        if numel(stim.blockOnset)<9||numel(stim.blockOffset)<8
            error('Fig1:Blocks','Expected at least nine block onsets and eight offsets.');
        end
        rows=cell(0,1);
        for iu=reshape(keep,1,[])
            active=false(numel(onset),1); bset=blockset(iu,:);
            if numel(bset)>=1&&bset(1)==1, active=active|(onset>=stim.blockOnset(3)&onset<=stim.blockOffset(5)); end
            if numel(bset)>=2&&bset(2)==1, active=active|(onset>=stim.blockOnset(6)&onset<=stim.blockOffset(8)); end
            if numel(bset)>=3&&bset(3)==1, active=active|onset>=stim.blockOnset(9); end
            rates=nan(2,3);
            sets=cell(2,6);
            for io=1:2
                ori=2+4*(io-1);
                for opto=0:1
                    mask=active&events.stimID(:)==ori&events.opto(:)==opto&isfinite(onset);
                    minRep=1; if opto==1, minRep=0; end
                    sets(io,1+3*opto:3+3*opto)={ ...
                        find(mask&events.blocktype(:)>0&events.deviant(:)==0&events.standard_rep(:)>minRep), ...
                        find(mask&events.blocktype(:)==0&events.deviant(:)==0), ...
                        find(mask&events.blocktype(:)>0&events.deviant(:)==1)};
                end
            end
            balance=sets;
            if ~prm.frMatchOptoTrials, balance=sets(:,1:3); end
            n=min(cellfun(@numel,balance(:)));
            if n<2, continue; end
            % Draw all sets in the original orientation/condition order.
            selected=cell(size(balance));
            for io=1:2
                for ic=1:size(balance,2)
                    pool=balance{io,ic}; selected{io,ic}=pool(randperm(numel(pool),n));
                end
            end
            for io=1:2
                for ic=1:3
                    times=onset(selected{io,ic});
                    rates(io,ic)=mean(count_spikes(spikes.times{iu},times+prm.timewin(:)'))/diff(prm.timewin);
                end
            end
            matched=n;
            rows{end+1,1}=table(string(name),iu,layers(iu), ...
                rates(1,1),rates(1,2),rates(1,3),rates(2,1),rates(2,2),rates(2,3),matched, ...
                'VariableNames',{'Session','UnitIndex','Layer','FR_s2','FR_c2','FR_d2', ...
                'FR_s6','FR_c6','FR_d6','NMatchedTrials'}); %#ok<AGROW>
        end
        if isempty(rows), error('Fig1:NoFRUnits','No neurons with matched S/C/D trials.'); end
        sessionTable=vertcat(rows{:});
        if height(sessionTable)<prm.minFRCells, error('Fig1:NoFRUnits','Too few valid FR neurons.'); end
        tables{end+1,1}=sessionTable; %#ok<AGROW>
        used(is)=true; reasons(is)="used";
    catch ME
        reasons(is)=string(ME.message);
        warning('Fig1:FRSkipped','FR: skipping %s: %s',name,ME.message);
    end
end
if isempty(tables), T=table(); else, T=vertcat(tables{:}); end
Session=string({sessions.name})'; Used=used; Reason=reasons;
diagnostics=table(Session,Used,Reason);
end

function T=validate_units(T)
rates={'FR_s2','FR_c2','FR_d2','FR_s6','FR_c6','FR_d6'};
if ~all(ismember([{'Session','UnitIndex'} rates],T.Properties.VariableNames))
    error('Fig1:UnitTable','unitTable needs Session, UnitIndex, and FR_s2/c2/d2/s6/c6/d6 in Hz.');
end
T.Session=string(T.Session);
for i=1:numel(rates)
    x=T.(rates{i});
    if ~isnumeric(x)||size(x,2)~=1||any(isinf(x)|x<0)
        error('Fig1:UnitTable','Rates must be nonnegative Hz values or NaN.');
    end
end
if numel(unique(T.Session+":"+string(T.UnitIndex)))~=height(T)
    error('Fig1:UnitTable','Duplicate session/unit identities in unitTable.');
end
end

function [units,summary]=summarize_fr(units,minCells)
sessions=unique(units.Session,'stable'); rows=cell(0,1); keep=false(height(units),1);
for i=1:numel(sessions)
    idx=find(units.Session==sessions(i)); U=units(idx,:);
    rates=[mean([U.FR_s2 U.FR_s6],2,'omitnan'), ...
        mean([U.FR_c2 U.FR_c6],2,'omitnan'),mean([U.FR_d2 U.FR_d6],2,'omitnan')];
    good=all(isfinite(rates),2);
    if sum(good)<minCells, continue; end
    keep(idx(good))=true; m=mean(rates(good,:),1);
    rows{end+1,1}=table(sessions(i),sum(good),m(1),m(2),m(3), ...
        m(2)-m(1),m(3)-m(2),m(3)-m(1), ...
        'VariableNames',{'Session','NCells','MeanS','MeanC','MeanD','SSA_CminusS','DD_DminusC','MMN_DminusS'}); %#ok<AGROW>
end
units=units(keep,:);
if isempty(rows), summary=table(); else, summary=vertcat(rows{:}); end
end

function index=accuracy_index(folder,threshold)
index=nan;
if isempty(threshold), return; end
S=load(fullfile(folder,'accuracy_orientation.mat'),'full_accuracy','full_accuracy_r');
if ~all(isfield(S,{'full_accuracy','full_accuracy_r'})), error('Fig1:Accuracy','Missing orientation accuracy variables.'); end
index=mean(S.full_accuracy(:),'omitnan')-mean(S.full_accuracy_r(:),'omitnan');
if ~isfinite(index)||index<threshold, error('Fig1:Accuracy','Orientation index %.4f is below the required %.4f.',index,threshold); end
end

function E=load_events(folder,preferV1)
files={'eventID.mat','eventID_v1.mat'};
if preferV1, files=files([2 1]); end
for i=1:numel(files)
    file=fullfile(folder,files{i});
    if isfile(file)
        S=load(file,'eventID'); E=S.eventID;
        needed={'stim_on','stimID','deviant','opto','blocktype','blockID','standard_rep'};
        if istable(E), fields=E.Properties.VariableNames; else, fields=fieldnames(E); end
        if ~all(ismember(needed,fields)), error('Fig1:Events','Missing required eventID columns in %s.',file); end
        % A plain struct also works with the existing trial-balancing helper.
        if istable(E), E=table2struct(E,'ToScalar',true); end
        return;
    end
end
S=load(fullfile(folder,'stim_v2.mat'));
% Rebuilding laser labels with nonempty optoStim requires FMAToolbox's InIntervals.
E=extract_eventID_optoMMN_table(S.stimOnset,S.stimID,S.blockOnset,S.blockOffset,S.optoStim,S.stimLaser);
if istable(E), E=table2struct(E,'ToScalar',true); end
end

function [S,source]=obtain_decoder(basepath,outdir,prm,cfg)
if ~isempty(fieldnames(prm.decoderData))
    S=prm.decoderData; validate_decoder(S); source='prepared decoderData'; return;
end
if ~prm.recomputeDecoder
    file=char(prm.decoderFile);
    if strcmp(file,'auto')
        candidates={fullfile(outdir,sprintf('Figure1_decoder_cond%d.mat',prm.conditionNumber)), ...
            fullfile(basepath,sprintf('decodeDeviant_equal_pos_neg_mixed_cond%d.mat',prm.conditionNumber))};
    elseif isempty(file)
        candidates={};
    else
        candidates={file};
    end
    for i=1:numel(candidates)
        if ~isfile(candidates{i})
            if ~strcmp(file,'auto'), error('Fig1:DecoderFile','Missing decoder file: %s.',candidates{i}); end
            continue;
        end
        try
            S=load(candidates{i}); validate_decoder(S); validate_cache_settings(S,cfg);
            source=candidates{i}; fprintf('Using saved five-condition decoding: %s\n',source); return;
        catch ME
            if ~strcmp(file,'auto'), rethrow(ME); end
            warning('Fig1:DecoderCache','Cannot reuse %s: %s',candidates{i},ME.message);
        end
    end
end
rng(prm.rngSeed,'twister');
S=compute_decoder(basepath,cfg); source='fresh nested decoding';
if prm.saveResults
    save(fullfile(outdir,sprintf('Figure1_decoder_cond%d.mat',prm.conditionNumber)),'-struct','S','-v7.3');
end
end

function validate_cache_settings(S,cfg)
fields=setdiff(fieldnames(cfg),{'useParallel','rngSeed'});
for i=1:numel(fields)
    field=fields{i};
    if ~isfield(S,field)||~isequaln(double(S.(field)(:)),double(cfg.(field)(:)))
        error('Fig1:DecoderSettings','Saved setting %s does not match; use recomputeDecoder=true.',field);
    end
end
% The original v3 script sets rng(1) but does not save the seed.
if isfield(S,'rngSeed')
    seedMatches=isequal(double(S.rngSeed),double(cfg.rngSeed));
else
    seedMatches=cfg.rngSeed==1;
end
if ~seedMatches, error('Fig1:DecoderSettings','Saved RNG seed does not match; use recomputeDecoder=true.'); end
end

function validate_decoder(S)
if ~isfield(S,'Session_name')||isempty(S.Session_name), error('Fig1:DecoderData','Missing decoder session identities.'); end
n=numel(S.Session_name); names={'aggregate','all','pos','neg','mixed'};
if numel(unique(string(S.Session_name(:))))~=n, error('Fig1:DecoderData','Decoder session names must be unique.'); end
for i=1:numel(names)
    for prefix={'Full_accuracy_','Accuracy_r_'}
        name=[prefix{1} names{i}];
        if ~isfield(S,name), error('Fig1:DecoderData','Missing %s; five decoding conditions are required.',name); end
        x=S.(name);
        if ~isnumeric(x)||size(x,1)~=2*n||isempty(x)||any(isinf(x(:))|x(:)<0|x(:)>1)
            error('Fig1:DecoderData','%s must contain two orientation rows per session and accuracies in [0,1] or NaN.',name);
        end
    end
end
end

function T=summarize_decoder(S)
validate_decoder(S);
Session=string(S.Session_name(:)); T=table(Session);
names={'aggregate','all','pos','neg','mixed'}; labels={'Aggregate','Full','Positive','Negative','Mixed'};
for i=1:numel(names)
    actual=pair_mean(mean(S.(['Full_accuracy_' names{i}]),2,'omitnan'));
    shuffle=pair_mean(mean(S.(['Accuracy_r_' names{i}]),2,'omitnan'));
    T.(['Actual' labels{i}])=actual; T.(['Shuffle' labels{i}])=shuffle;
    T.(['Index' labels{i}])=actual-shuffle;
end
end

function S=compute_decoder(basepath,cfg)
sessions=find_sessions(basepath,cfg.condition_number); S=cfg;
cellGroups={'all','pos','neg','mixed','non'};
names=[{'aggregate'} cellGroups];
for i=1:numel(names)
    S.(['Full_accuracy_' names{i}])=zeros(0,cfg.nrep*cfg.nFolds);
    S.(['Accuracy_r_' names{i}])=zeros(0,cfg.nrep);
end
for i=1:numel(cellGroups)
    S.N_array.(cellGroups{i})=zeros(0,cfg.nrep);
end
S.Session_name=cell(0,1); S.Session_index=zeros(0,1);
reason=strings(numel(sessions),1); used=false(numel(sessions),1);
svm=@(Xtr,ytr,Xts)predict(fitcecoc(Xtr,ytr,'Options',statset('UseParallel',false)),Xts);
accuracy=@(y,yhat)mean(y==yhat);
for is=1:numel(sessions)
    name=sessions(is).name; folder=fullfile(sessions(is).folder,name);
    try
        index=accuracy_index(folder,cfg.indexThresh);
        E=load_events(folder,false);
        [spikes,~,~,~]=extract_spikeinfo(folder,name,1,1);
        onset=E.stim_on(:);
        if isempty(onset)||any(~isfinite(onset)), error('Fig1:Events','Invalid or empty stimulus onsets.'); end
        counts=zeros(numel(onset),numel(spikes.times));
        for iu=1:numel(spikes.times)
            counts(:,iu)=count_spikes(spikes.times{iu},onset+cfg.twin);
        end
        rate=mean(counts,1)/diff(cfg.twin);
        edges=min(onset+cfg.twin(1)):cfg.bin5min_sec:max(onset+cfg.twin(2));
        stationary=true(1,size(counts,2));
        if numel(edges)>=3
            for iu=1:numel(spikes.times)
                stationary(iu)=mean(histcounts(spikes.times{iu},edges)==0)<cfg.maxZeroBinFrac;
            end
        end
        keep=stationary&rate>cfg.minFR_Hz&spikes.isCell(:)'==1;
        counts=counts(:,keep);
        if size(counts,2)<cfg.minCells, error('Fig1:DecoderUnits','Only %d eligible units; required %d.',size(counts,2),cfg.minCells); end
        row=extract_row_MMNcondition_block(E,1,1);
        if min([numel(row.s2),numel(row.d2),numel(row.s6),numel(row.d6)])<cfg.nFolds
            error('Fig1:DecoderTrials','Not enough S/D trials for the requested folds.');
        end
        X6=counts([row.s6;row.d6],:); y6=[zeros(numel(row.s6),1);ones(numel(row.d6),1)];
        X2=counts([row.s2;row.d2],:); y2=[zeros(numel(row.s2),1);ones(numel(row.d2),1)];
        full=struct(); shuffle=struct(); sizes=struct();
        for i=1:numel(names)
            full.(names{i})=nan(2,cfg.nrep*cfg.nFolds);
            shuffle.(names{i})=nan(2,cfg.nrep);
        end
        for i=1:numel(cellGroups)
            sizes.(cellGroups{i})=nan(2,cfg.nrep);
        end
        for ir=1:cfg.nrep
            fprintf('Figure 1 decoder: %s repeat %d/%d\n',name,ir,cfg.nrep);
            [R6,R2]=decode_mmn_twoOri_nested(X6,y6,X2,y2,diff(cfg.twin), ...
                cfg.nFolds,cfg.nShuffle,cfg.alphaDD,cfg.significantCellsOnly,cfg.minN, ...
                true,false,svm,accuracy,cfg.useParallel);
            cols=(ir-1)*cfg.nFolds+(1:cfg.nFolds);
            for i=1:numel(names)
                field=names{i};
                full.(field)(:,cols)=[R6.(field);R2.(field)];
                shuffle.(field)(:,ir)=[mean(R6.([field '_sh'])(:),'omitnan');mean(R2.([field '_sh'])(:),'omitnan')];
            end
            for i=1:numel(cellGroups)
                field=cellGroups{i};
                sizes.(field)(:,ir)=[mean(R6.n.(field),'omitnan');mean(R2.n.(field),'omitnan')];
            end
        end
        for i=1:numel(names)
            field=names{i};
            S.(['Full_accuracy_' field])=[S.(['Full_accuracy_' field]);full.(field)];
            S.(['Accuracy_r_' field])=[S.(['Accuracy_r_' field]);shuffle.(field)];
        end
        for i=1:numel(cellGroups)
            field=cellGroups{i};
            S.N_array.(field)=[S.N_array.(field);sizes.(field)];
        end
        S.Session_name{end+1,1}=name; S.Session_index(end+1,1)=index;
        used(is)=true; reason(is)="used";
    catch ME
        reason(is)=string(ME.message);
        warning('Fig1:DecoderSkipped','Decoder: skipping %s: %s',name,ME.message);
    end
end
Session=string({sessions.name})'; Used=used; Reason=reason;
S.diagnostics=table(Session,Used,Reason);
S.selectionMethod='Training-only MMN sign masks and training-only feature normalization';
S.shuffleMethod='Training-label permutation with each true-training-label feature mask held fixed';
if isempty(S.Session_name), error('Fig1:NoDecoderSessions','No sessions passed decoder inclusion; inspect skipped-session warnings.'); end
end

function counts=count_spikes(times,intervals)
% Counts in [start,end), allowing overlapping and unsorted trial windows.
if isempty(intervals), counts=zeros(0,1); return; end
edges=unique(intervals(:)); times=double(times(:)); times=times(times<edges(end));
[~,start]=ismember(intervals(:,1),edges); [~,stop]=ismember(intervals(:,2),edges);
cumulative=[0;cumsum(histcounts(times,edges)')];
counts=cumulative(stop)-cumulative(start);
end

function values=pair_mean(x)
values=mean(reshape(x,2,[]),1,'omitnan')';
end

function T=paired_statistics(data,names,pairs)
n=size(pairs,1); Comparison=strings(n,1); nSessions=zeros(n,1);
MeanDifference=nan(n,1); pValue=MeanDifference;
for i=1:n
    Comparison(i)=string(names{pairs(i,2)})+" - "+string(names{pairs(i,1)});
    d=data(:,pairs(i,2))-data(:,pairs(i,1)); d=d(isfinite(d));
    nSessions(i)=numel(d); MeanDifference(i)=mean(d); pValue(i)=difference_test(d);
end
pHolm=holm(pValue); Test=repmat("Two-sided paired t-test; Holm within panel/family",n,1);
T=table(Comparison,nSessions,MeanDifference,pValue,pHolm,Test);
end

function T=zero_statistics(data,names)
n=size(data,2); Condition=string(names(:)); nSessions=zeros(n,1); MeanIndex=nan(n,1); pValue=MeanIndex;
for i=1:n
    d=data(:,i); d=d(isfinite(d)); nSessions(i)=numel(d); MeanIndex(i)=mean(d); pValue(i)=difference_test(d);
end
pHolm=holm(pValue); Test=repmat("Two-sided one-sample t-test versus zero; Holm across five conditions",n,1);
T=table(Condition,nSessions,MeanIndex,pValue,pHolm,Test);
end

function p=difference_test(d)
p=nan;
if numel(d)<2, return; end
if all(d==0), p=1; else, [~,p]=ttest(d); end
end

function adjusted=holm(p)
adjusted=nan(size(p)); idx=find(isfinite(p)); [ordered,order]=sort(p(idx));
if isempty(idx), return; end
values=min(1,cummax(ordered.*(numel(idx):-1:1)'));
adjusted(idx(order))=values;
end

function tf=positive_integer(x)
tf=isnumeric(x)&&isscalar(x)&&isfinite(x)&&x>=1&&x==fix(x);
end

function tf=logical_scalar(x)
tf=islogical(x)&&isscalar(x);
end
