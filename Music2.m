function [M,archivePath] = Music2(varargin)
% MUSIC2  Beyond Neural Oscillations: Complexity Synchronization Across EEG
% Networks During Musical Performance. Ninth revision, single-file analysis.
% Run this file to compare six musical conditions with Rest within musicians.
% All study functions are local to this file. No external study code is needed.
%
%   [M,Z] = Music2;              Full analysis. M is the run folder and Z its ZIP.
%   Music2('main')               Main figures, inference and sensitivity analyses
%   Music2('supplement')         Supplement, including all primary window checks
%   [M,Z] = Music2('tables',R);  Rebuild Tables 1 and S1-S3 from an extracted
%                                complete Music2 run R without loading EEG
%   Music2('selftest')           Optional synthetic checks without study data
%   [M,Z] = Music2('zip',M);     Archive a completed run again without reading EEG
%
% MATLAB R2022b or newer with the JVM, Signal Processing Toolbox and Statistics
% and Machine Learning Toolbox. Parallel Computing Toolbox is optional.
% Supply the preprocessed D*_B*_T*_ICApruned.set recordings with any companion
% .fdt files in the same folder. Set cfg.EEGFolder below or use the picker.
% Dyad 9 is excluded. The unit of inference is the musician.
%
% Each analysis creates a dated Music2 folder under Downloads by default.
% Set cfg.ResumeFolder only for a run made with this revision and the same data.
% A full run puts all 15 figure PDFs, four CSV and LaTeX tables, and the
% manuscript's aggregate analysis CSVs in UNIFIED_PUBLICATION/REVISION_9.
% Table S1 compares observed and surrogate changes within musicians. The
% full and tables-only modes both compute the test from matched recordings.
% The .tex fragments replace only the tabular* blocks in the table floats.
% Results.csv and Revision9_checks.csv distinguish computed results from
% rounded manuscript values. The checks never set estimates or select data.
% The 'tables' option reads the original CSVs from a completed run with
% eight IAAFT replicates. It writes a new sibling folder and ZIP. It cannot
% use the aggregate Overleaf tables alone or replace the full figure run.
% The full run uses an overall timebar and per-recording checkpoints. Set
% ResumeFolder to this release's interrupted run directory to reuse them.
% The program archives the entire run beside its folder and verifies the ZIP.
% Keep space available for both copies. Earlier ZIPs are never overwritten.
% Keep the run private. Logs, checkpoints and tables can include participant
% codes, file paths and derived EEG data. Only the source is intended for GitHub.

archivePath='';
mode='all';
if nargin>0
    mode=validatestring(varargin{1},{'all','main','supplement','selftest','reliability','zip','tables'});
end
if strcmp(mode,'tables')
    assert(nargin==2,'Use Music2(''tables'',runFolder) with an extracted complete run.');
    [M,archivePath]=music2_tables_only(varargin{2});
    return
end
if strcmp(mode,'reliability')
    M=CS_reliability_test_scaling_series_Strength(varargin{2:end});
    return
end
if strcmp(mode,'zip')
    assert(nargin==2 && (ischar(varargin{2}) || ...
        (isstring(varargin{2}) && isscalar(varargin{2}))), ...
        'Use Music2(''zip'',runFolder) with a completed Music2 folder.');
    M=char(varargin{2});
    assert(isrow(M) && ~contains(M,{'*','?'}) && isfolder(M) && ...
        isfile(fullfile(M,'RUN_MANIFEST.mat')) && ...
        any(cellfun(@(f)isfile(fullfile(M,f)), ...
        {'RUN_COMPLETE_ALL.txt','RUN_COMPLETE_MAIN.txt','RUN_COMPLETE_SUPPLEMENT.txt'})), ...
        'Choose a completed Music2 run folder.');
    bar=music2_progress(3);
    cleanup=onCleanup(bar.dispose); %#ok<NASGU>
    bar.beginStage('Compressing and verifying results',3,3);
    archivePath=music2_zip_results(M,bar);
    bar.finish();
    fprintf('Verified results ZIP   %s\n',archivePath);
    return
end
assert(nargin<=1,'Expected a single analysis mode.');
assert(usejava('jvm'),'Start MATLAB with its bundled Java runtime to verify ZIP files.');
if strcmp(mode,'selftest')
    Music2_selftest();
    if nargout>0,M=[];end
    return
end
sourceFile=[mfilename('fullpath') '.m'];
[M,archivePath]=music2_run(mode,Music2_settings(),sourceFile);
end

% Optional settings for the full run. Defaults reproduce the revised package.
function cfg = Music2_settings()
% Leave EEGFolder blank for automatic discovery or the folder picker.
% BEGIN MUSIC2 SETTINGS
cfg.EEGFolder = '';
cfg.OutputRoot = '';         % Default: Downloads, otherwise current folder
cfg.ResumeFolder = '';       % An existing Music2_... run folder from THIS release
cfg.UseParallel = true;      % Falls back to serial without a local pool
cfg.MaxWorkers = 0;          % 0 uses the default pool size
cfg.IAAFTReplicates = 8;     % Per valid primary channel-window. 0 = event audit only
cfg.IAAFTMaxIterations = 20; % Iteration cap per replicate
cfg.ExampleSeed = 20261220;
cfg.InteractivePreviews = false; % true to inspect and accept the example fits
% END MUSIC2 SETTINGS
end

%% Run the study

function [OUT,archivePath]=music2_run(mode,cfg,sourceFile)
mode=validatestring(mode,{'main','supplement','all'});
main=~strcmp(mode,'supplement'); supp=~strcmp(mode,'main');
validateattributes(cfg.IAAFTReplicates,{'numeric'},{'integer','nonnegative','scalar','finite'});
assert(cfg.IAAFTReplicates~=1,'Use 0 or at least two IAAFT replicates.');
validateattributes(cfg.IAAFTMaxIterations,{'numeric'},{'positive','integer','scalar','finite'});
validateattributes(cfg.MaxWorkers,{'numeric'},{'integer','nonnegative','scalar','finite'});
prior=rng; restore=onCleanup(@()rng(prior)); %#ok<NASGU>
noiseWeight=max(1,8*cfg.IAAFTReplicates);
% Weights approximate relative work. Completion counts refer to files or stages.
bar=music2_progress(1+30+3+1+(2+noiseWeight+7)+supp*(66+1+8+14+6+2+2+1)+1+3);
cleanup=onCleanup(bar.dispose); %#ok<NASGU>
bar.beginStage('Checking files and settings',1,3);
for tool={'butter','filtfilt','hilbert','tiedrank','signrank','corr','prctile','exportgraphics'}
    assert(~isempty(which(tool{1})),'Required MATLAB function unavailable: %s',tool{1});
end
[files,OUT]=music2_inputs(cfg,sourceFile);
fprintf('Music2 output folder   %s\n',OUT);
diary(fullfile(OUT,'RUN_LOG.txt'));diary on
stopLog=onCleanup(@()diary('off')); %#ok<NASGU>
bar.update(1);
P=music2_parameters(cfg,main);
eegFolder=files(1).folder;
if cfg.UseParallel && license('test','Distrib_Computing_Toolbox')
    try
        pool=gcp('nocreate');
        if isempty(pool)
            if cfg.MaxWorkers>0,pool=parpool('local',cfg.MaxWorkers);else,pool=parpool('local');end
        end
        P.UseParallel=~isempty(pool);
    catch err
        warning('Music2:Serial','Using serial processing. %s',err.message);
    end
end
save(fullfile(OUT,'APPROVED_PARAMETERS.mat'),'P','cfg','mode','eegFolder');
[montage,names,edges,I,J,minCh,letters]=music2_regions();
regions=table(string(letters(:)),string(names(:)),cellfun(@numel,montage(:)),minCh(:), ...
    string(cellfun(@(z)strjoin(z,', '),montage(:),'UniformOutput',false)), ...
    'VariableNames',{'Code','Region','NominalChannels','RequiredChannels','Electrodes'});
writetable(regions,fullfile(OUT,'ROI_DEFINITIONS.csv'));
writetable(table(string(edges(:)),I(:),J(:),'VariableNames',{'Edge','Node1','Node2'}),fullfile(OUT,'EDGE_ORDER.csv'));
bar.update(2);
music2_pilot(files,P,OUT);
bar.update(3);
% The primary extraction always includes the same features, regardless of entry point.
D=fullfile(OUT,'FULL_COHORT_ROBUSTNESS');
[results,R,C,Craw,Cplv,Cspec]=music2_cohort(files,P,OUT,bar);
bar.beginStage('Coverage and musician statistics',1,2);
music2_audit(files,results,R,P,D);
bar.update(1);
music2_validation(OUT);
bar.update(2);
% Supplementary Tables S1-S3 also require primary trajectories and IAAFT.
bar.beginStage('Window-matched comparisons and figures',2,2);
if main,music2_figures(files,results,C,Craw,Cplv,Cspec,P,OUT);end
bar.update(1);
music2_slow_report(results,P,D,fullfile(OUT,'FIGURES','MAIN'));
bar.update(2);
bar.beginStage('Primary window and IAAFT diagnostics',noiseWeight,numel(files));
cache=fullfile(D,'CHECKPOINTS');
noiseFolder=fullfile(D,sprintf('IAAFT_R%d_I%d',P.IAAFTReplicates,P.IAAFTMaxIterations));
noise=music2_map(files,@(file,k)noiseJob(file,k,cache,P),noiseFolder,P.UseParallel,bar);
music2_write_window_diagnostics(noise,P,D);
clear noise
V=fullfile(OUT,'UNIFIED_PUBLICATION','STATISTICAL_VALIDATION');
Q=fullfile(OUT,'UNIFIED_PUBLICATION','REVISION_9');
bar.beginStage('Matched networks, crossing rates and paper tables',7,7);
music2_extra_checks(OUT,P,bar,V,Q);
clear results R C Craw Cplv Cspec
if supp
    music2_stripes(files,P,OUT,bar);
    S=fullfile(OUT,'V15_ESTIMATOR_RENEWAL_DIAGNOSTICS');
    if ~isfolder(S),mkdir(S);end
    music2_supplement(S,files,P,bar);
    bar.beginStage('Assembling supplementary figures',1,1);
    music2_assemble(OUT,S);
    bar.update(1);
end
bar.beginStage('Collecting and verifying paper outputs',1,1);
music2_collect_paper(OUT,Q,main,supp,P);
assert(isfile(fullfile(V,'PRIMARY_6p4s_50pct_COMPLETE_PRIMARY_RESULTS.csv')),'Primary summary missing.');
if main
    assert(isfile(fullfile(D,'MDEA_WINDOW_DIAGNOSTICS','WINDOW_SUMMARY.csv')) && ...
        isfile(fullfile(D,'SLOW_COMPARATORS','SLOW_EFFECT_PATTERN.csv')) && ...
        isfile(fullfile(V,'PRIMARY_6p4s_50pct_NETWORK_SIX_TASK_HOLM.csv')),'Missing analysis outputs.');
    assert(isfile(fullfile(V,'Exploratory_exact_tests.csv')) && ...
        isfile(fullfile(V,'EXPLORATORY_METHODS.txt')),'Missing sensitivity tests.');
    if P.IAAFTReplicates>0
        assert(isfile(fullfile(V,'Exploratory_IAAFT_networks.csv')) && ...
            isfile(fullfile(V,'IAAFT_NETWORK_COVERAGE.csv')),'Missing surrogate network outputs.');
    end
    for k=1:8
        assert(isfile(fullfile(OUT,'FIGURES','MAIN','VECTOR_PDF',sprintf('Fig%02d.pdf',k))) && ...
            isfile(fullfile(OUT,'FIGURES','MAIN','JPG_600DPI',sprintf('Fig%02d.jpg',k))), ...
            'Missing figure %d',k);
    end
end
if supp
    assert(isfile(fullfile(OUT,'UNIFIED_PUBLICATION','SUPPLEMENTARY','ALL_SUPPLEMENTARY_FIGURES.pdf')),'Supplement missing.');
end
fid=fopen(fullfile(OUT,['RUN_COMPLETE_' upper(mode) '.txt']),'w');
assert(fid>=0,'Could not write the run completion record.');
fprintf(fid,'Music2 %s run completed %s\nRetained recordings %d\n',mode,datestr(now),numel(files));
fclose(fid);
bar.update(1);
fprintf('Music2 %s analysis complete. Results saved in %s\n',mode,OUT);
% Close the diary before making the inventory. No result file changes during compression.
clear stopLog
bar.beginStage('Compressing and verifying results',3,3);
try
    archivePath=music2_zip_results(OUT,bar);
catch err
    fprintf(2,'Run files are intact in %s. Retry with Music2(''zip'',runFolder).\n',OUT);
    rethrow(err);
end
bar.finish();
fprintf('Verified results ZIP   %s\n',archivePath);
end

function groups=noiseJob(file,k,cache,P)
% Reload only the primary inputs. No repetition of observed MDEA fits.
cached=load(fullfile(cache,sprintf('record_%04d.mat',k)),'result','recordName');
assert(strcmp(cached.recordName,file.name),'Recording checkpoint mismatch.');
rows=cached.result.rows; groups=cell(5,1);
for gi=1:numel(rows)
    a=rows{gi};
    if isempty(a)||a.WindowSeconds~=P.WindowSeconds||a.Overlap~=P.Overlap,continue;end
    [data,fs,~,loc]=read_set_file(fullfile(file.folder,file.name));
    lab=string({loc.labels});lab=lab(:);nw=a.WindowSamples;
    starts=1:a.StepSamples:(size(data,2)-nw+1);
    assert(fs==a.Fs && numel(starts)==a.NWindows,'EEG geometry changed since extraction.');
    for g=1:5
        q=a.Inputs{g};if isempty(q),continue;end
        idx=q.idx;
        assert(isequal(lab(idx),q.labels),'EEG channels changed since extraction.');
        groups{g}=music2_window_diagnostics(double(data(idx,:,1)),lab(idx),starts,nw,fs, ...
            q.vals,q.fits,q.events,P,k,file.name,a.Task,g);
    end
    break
end
end

function [files,OUT]=music2_inputs(cfg,sourceFile)
% Verify identities and input versions before reusing completed work.
home=getenv('USERPROFILE');if isempty(home),home=getenv('HOME');end
root=char(cfg.OutputRoot);
if isempty(root)
    root=fullfile(home,'Downloads');if ~isfolder(root),root=pwd;end
end
if ~isfolder(root),mkdir(root);end
folder=char(cfg.EEGFolder);
resume=char(cfg.ResumeFolder);
if ~isempty(resume)
    mf=fullfile(resume,'RUN_MANIFEST.mat');
    assert(isfile(mf),'ResumeFolder needs a RUN_MANIFEST.mat created by this revision.');
    prev=load(mf,'manifest');
    if isempty(folder),folder=prev.manifest.folder;end
end
pattern='D*_B*_T*_ICApruned.set';
if isempty(folder)
    roots=unique({root,fullfile(home,'Desktop'),fullfile(home,'Documents'),pwd},'stable');
    for j=1:numel(roots)
        if ~isfolder(roots{j}),continue;end
        z=dir(fullfile(roots{j},'**',pattern)); if isempty(z),continue;end
        [dirs,~,ii]=unique(string({z.folder}));
        hits=find(accumarray(ii(:),1)>=108);
        if numel(hits)==1,folder=char(dirs(hits));break;end
        if numel(hits)>1,break;end
    end
    if isempty(folder)
        folder=uigetdir(root,'Choose the folder containing the Music2 EEG .set files');
        if isequal(folder,0),error('No EEG folder selected.');end
    end
end
files=dir(fullfile(folder,pattern));
assert(~isempty(files),'No matching .set recordings in %s',folder);
[~,order]=sort({files.name});files=files(order);folder=files(1).folder;
ids=zeros(numel(files),3);
for k=1:numel(files)
    tok=regexp(files(k).name,'^D(\d+)_B(\d+)_T(\d+)_ICApruned\.set$','tokens','once','ignorecase');
    assert(~isempty(tok),'Unexpected filename %s',files(k).name);
    ids(k,:)=str2double(tok);
end
nInput=numel(files);excluded=ids(:,1)==9;
files=files(~excluded);ids=ids(~excluded,:);
contexts=unique(ids(:,1:2),'rows');
assert(isequal(unique(ids(:,1)),(1:8)') && size(contexts,1)==16 && ...
    all(accumarray(contexts(:,1),1)==2),'Expected two distinct musicians per dyad in D1-D8.');
assert(all(ismember(ids(:,3),0:6)) && size(unique(ids,'rows'),1)==size(ids,1), ...
    'Expected unique musician/task codes T00 to T06. Check for duplicates.');
assert(nnz(ids(:,3)==0)==16,'Each musician needs one T00 Rest file.');
if numel(files)~=108
    warning('Music2:Count','Found %d retained recordings. The manuscript reports 108.',numel(files));
end
manifest=struct;manifest.folder=folder;
companions=dir(fullfile(folder,'*'));companions=companions(endsWith({companions.name},'.fdt','IgnoreCase',true));
sources=[files(:);companions(:)];
manifest.sources=table(string({sources.name})',[sources.bytes]',[sources.datenum]', ...
    'VariableNames',{'Name','Bytes','Modified'});
% Cache identity includes the exact analysis source, not editable path settings.
% Compare only this file. An unrelated script in the same folder is irrelevant.
% Path and worker settings may change on restart. Analysis settings are checked below.
source=fileread(sourceFile);
source=strrep(source,sprintf('\r\n'),sprintf('\n'));
first=regexp(source,'(?m)^% BEGIN MUSIC2 SETTINGS$','start');
last=regexp(source,'(?m)^% END MUSIC2 SETTINGS$','end');
assert(isscalar(first) && isscalar(last) && first<last,'The settings markers in Music2 are missing or ambiguous.');
manifest.format='Music2_revision9_v1';
manifest.code=[source(1:first-1) source(last+1:end)];
manifest.IAAFT=[cfg.IAAFTReplicates cfg.IAAFTMaxIterations];manifest.seed=cfg.ExampleSeed;
if isempty(resume)
    OUT=fullfile(root,['Music2_' datestr(now,'yyyymmdd_HHMMSS_FFF')]);
    assert(~isfolder(OUT),'Output folder already exists. Please rerun.');
    mkdir(OUT);
    save(fullfile(OUT,'RUN_MANIFEST.mat'),'manifest');
else
    assert(isequaln(prev.manifest,manifest), ...
        'Resume settings, data or code differ. Clear cfg.ResumeFolder and use a fresh output folder.');
    OUT=resume;
end
fid=fopen(fullfile(OUT,'COHORT_EXCLUSION_AUDIT.txt'),'w');
fprintf(fid,'Source folder   %s\nFiles found   %d\nDyad 9 files excluded before analysis   %d\nRetained   %d\nMusicians   %d\n', ...
    folder,nInput,nnz(excluded),numel(files),size(contexts,1));fclose(fid);
end

function P=music2_parameters(cfg,main)
% Primary settings and reproducible seeds shared by the scripts and tests.
P=struct('WindowSeconds',6.4,'Overlap',.50,'StripeWidth',.18, ...
    'Rule',1,'ST',.20,'EN',.80,'SweepWindowSeconds',[3.2 6.4 9.6], ...
    'SweepOverlaps',[0 .5 .75],'SweepMaxFiles',4,'SweepNSurrogates',100, ...
    'SweepSeed',240924,'RobustNSurrogates',2000,'RobustSeed',240924, ...
    'RobustMinShiftSeconds',30,'RobustMinSamples',8,'RobustAlpha',.05, ...
    'OmnibusPermutations',2000,'OmnibusSeed',260925,'StripeSweep',[.15 .18 .20], ...
    'StripeSweepWindowSeconds',6.4,'StripeSweepOverlap',.50, ...
    'RunPLVComparison',true,'PLVBands',[4 8;8 13;13 30],'PLVFilterOrder',2, ...
    'RunSpectralComparators',true,'SpectralBandHz',[8 30], ...
    'SpectralWindowSeconds',6.4,'SpectralWindowOverlap',.50, ...
    'SpectralSegmentSec',2,'SpectralSegmentOverlap',.50,'MinSpectralSegments',5, ...
    'IAAFTReplicates',cfg.IAAFTReplicates,'IAAFTMaxIterations',cfg.IAAFTMaxIterations, ...
    'IAAFTSeed',915723,'ExampleSeed',cfg.ExampleSeed,'GeneratePaperFigures',main, ...
    'InteractivePreviews',cfg.InteractivePreviews,'UseParallel',false);
P.PaperDPI=600;
P.SweepChannels={'FT7','F3','C3','O1'};
P.PLVBandNames={'Theta','Alpha','Beta'};
end

function [montage,names,edges,I,J,minCh,letters] = music2_regions()
% Music2 section 2.4. Preserve the original node order and the sign of CS.
letters={'T','F','C','P','O'};
names={'Temporal','Frontal','Central','Parietal','Occipital'};
montage={{'FT7','FT8','T7','T8','TP7','TP8'}, ...
 {'AF3','AF4','AF7','AF8','AFz','F1','F2','F3','F4','F5','F6','F7','F8','Fz'}, ...
 {'FC1','FC2','FC3','FC4','C1','C2','C3','C4','C5','C6','Cz'}, ...
 {'CP1','CP2','CP3','CP4','P1','P2','P3','P4','P5','P6','P7','P8','Pz'}, ...
 {'PO3','PO4','PO7','PO8','O1','O2','Oz'}};
pairs=nchoosek(1:5,2);
I=pairs(:,1)'; J=pairs(:,2)';
edges=strcat(letters(I),'-',letters(J));
minCh=max(2,ceil(.30*cellfun(@numel,montage)));
assert(numel(unique([montage{:}]))==51 && isequal(minCh,[2 5 4 4 3]),'Check ROI membership.');
end

%% Progress, checkpoints and recording jobs

function api=music2_progress(total)
% Nested functions share the client state without a separate class file.
% Each worker sends completion to the client through the data queue.
t0=tic;
h=[];tick=[];base=0;weight=0;count=0;n=1;stage='Preparing analysis';
lastLog=-1;shut=false;painting=false;
api=struct('beginStage',@beginStage,'update',@update,'finish',@finish,'dispose',@dispose);
if usejava('desktop')
    try
        h=waitbar(0,stage,'Name','Music2   |   Overall progress','CloseRequestFcn',@(~,~)[]);
        set(h,'Units','pixels');
        pos=get(h,'Position');
        set(h,'Position',[pos(1:2) max(535,pos(3)) max(112,pos(4))]);
        tick=timer('ExecutionMode','fixedSpacing','Period',2,'BusyMode','drop','TimerFcn',@paint);
        start(tick);
    catch err
        warning('Music2:Progress','Timebar setup: %s',err.message);
    end
end
    function beginStage(name,newWeight,numSteps)
        base=base+weight;
        weight=newWeight;n=max(1,numSteps);count=0;
        stage=name;lastLog=-1;
        paint();
    end
    function update(k)
        count=max(count,min(k,n));paint();
    end
    function finish()
        base=total;weight=0;n=1;count=1;
        stage='Complete';paint();
    end
    function paint(varargin)
        if shut || painting,return;end
        painting=true;
        paintGuard=onCleanup(@releasePaint); %#ok<NASGU>
        frac=min(1,(base+weight*count/n)/total);
        elapsed=toc(t0);
        if frac>0
            eta=elapsed*(1-frac)/frac;
            finishTime=datestr(now+eta/86400,'mmm dd HH:MM:SS');
            remaining=music2_elapsed(eta);
        else
            remaining='estimating';finishTime='estimating';
        end
        lines={sprintf('%.1f%% overall    |    %s    %d/%d',frac*100,stage,count,n), ...
            sprintf('Elapsed %s    |    Remaining %s    |    Finish %s', ...
            music2_elapsed(elapsed),remaining,finishTime)};
        if ~isempty(h) && isgraphics(h)
            waitbar(frac,h,lines);
            drawnow limitrate
        elseif floor(100*frac)>lastLog
            lastLog=floor(100*frac);
            fprintf('%s    %s\n',lines{:});
        end
    end
    function releasePaint()
        painting=false;
    end
    function dispose()
        shut=true;
        if ~isempty(tick) && isvalid(tick)
            stop(tick);delete(tick);
        end
        if ~isempty(h) && isgraphics(h),delete(h);end
    end
end

function s=music2_elapsed(t)
t=max(0,round(t));
s=sprintf('%02d:%02d:%02d',floor(t/3600),mod(floor(t/60),60),mod(t,60));
end

function out=music2_map(files,job,folder,useParallel,progress)
% Independent jobs write an atomic checkpoint before reporting completion.
% The parent verifies the run manifest before reading any checkpoints.
if ~isfolder(folder),mkdir(folder);end
n=numel(files);
out=cell(n,1); done=false(n,1);
for k=1:n
    f=fullfile(folder,sprintf('record_%04d.mat',k));
    if ~isfile(f),continue;end
    try
        cached=load(f,'recordName','result');
        if strcmp(cached.recordName,files(k).name)
            out{k}=cached.result; done(k)=true;
        end
    catch err
        warning('Music2:Cache','Cannot read %s. Recomputing. %s',f,err.message);
    end
end
todo=find(~done); nDone=nnz(done);
progress.update(nDone);
if isempty(todo),return;end
fresh=cell(numel(todo),1);
if useParallel
    try
        q=parallel.pool.DataQueue;
        listener=afterEach(q,@recordDone);
        clean=onCleanup(@()delete(listener));
        parfor j=1:numel(todo)
            k=todo(j);
            fresh{j}=runOne(job,files(k),k,folder);
            send(q,k);
        end
        drawnow
        clear clean
    catch err
        clear clean
        warning('Music2:Retry','Parallel stage interrupted. Retrying unfinished files in series. %s',err.message);
        out=music2_map(files,job,folder,false,progress);
        return
    end
else
    for j=1:numel(todo)
        k=todo(j);
        fresh{j}=runOne(job,files(k),k,folder);
        recordDone(k);
    end
end
out(todo)=fresh;
progress.update(n);
    function recordDone(~)
        nDone=nDone+1;progress.update(nDone);
    end
end

function result=runOne(job,file,k,folder)
result=job(file,k);
recordName=file.name;
tmp=[tempname(folder) '.mat'];
save(tmp,'recordName','result','-v7');
movefile(tmp,fullfile(folder,sprintf('record_%04d.mat',k)),'f');
end

%% EEG input and MDEA

function [data, fs, times, chanlocs, EEG] = read_set_file(setFile)
% read_set_no_eeglab
% Standalone reader for many EEGLAB .set files WITHOUT EEGLAB.
%
% INPUT:
%   setFile : full path to .set file
%
% OUTPUT:
%   data     : EEG data array [nbchan x pnts x trials]
%   fs       : sampling rate
%   times    : time vector (if available)
%   chanlocs : channel locations (if available)
%   EEG      : loaded EEG struct
%
% NOTES:
% - Works for many .set files saved as MATLAB structs.
% - Supports embedded data or external .fdt binary data.
% - Does NOT reproduce all EEGLAB behavior.
% - Assumes .fdt data are stored as float32 in little-endian order,
%   which is the common EEGLAB case.
%
% Example:
%   [data, fs, times, chanlocs, EEG] = read_set_no_eeglab('myfile.set');
%   x = squeeze(data(1,:,1));
%   t = times / 1000;   % if times are in ms
%   plot(t, x)

    if nargin < 1 || isempty(setFile)
        error('You must provide the path to a .set file.');
    end

    if ~isfile(setFile)
        error('File not found: %s', setFile);
    end

    [folder, ~, ext] = fileparts(setFile);
    if ~strcmpi(ext, '.set')
        error('Input file must have extension .set');
    end

    % -------------------- Try loading as MATLAB file --------------------
    S = load(setFile, '-mat');

    % Find EEG struct
    if isfield(S, 'EEG')
        EEG = S.EEG;
    else
        % Sometimes the file may directly contain fields instead of EEG
        % Wrap them into EEG if they look like EEG fields
        possibleFields = fieldnames(S);
        if any(strcmpi(possibleFields, 'data')) || any(strcmpi(possibleFields, 'srate'))
            EEG = S;
        else
            error('Could not find EEG struct inside .set file.');
        end
    end

    % -------------------- Basic metadata --------------------
    fs = [];
    times = [];
    chanlocs = [];

    if isfield(EEG, 'srate')
        fs = EEG.srate;
    end

    if isfield(EEG, 'times')
        times = EEG.times;
    else
        % Construct times if not present
        if isfield(EEG, 'xmin') && isfield(EEG, 'xmax') && isfield(EEG, 'pnts')
            times = linspace(EEG.xmin, EEG.xmax, EEG.pnts);
            % If values look like seconds, user can keep them as seconds.
            % EEGLAB often stores EEG.times in ms, but xmin/xmax are often in seconds.
        end
    end

    if isfield(EEG, 'chanlocs')
        chanlocs = EEG.chanlocs;
    end

    % -------------------- Load data --------------------
    if ~isfield(EEG, 'data')
        error('EEG struct found, but no EEG.data field exists.');
    end

    % Case 1: data already numeric inside .set
    if isnumeric(EEG.data)
        data = EEG.data;
        return
    end

    % Case 2: EEG.data is a filename string pointing to .fdt
    if ischar(EEG.data) || isstring(EEG.data)
        fdtName = char(EEG.data);

        % If empty string, then data are missing
        if isempty(strtrim(fdtName))
            error('EEG.data is empty. Could not locate embedded data or .fdt filename.');
        end

        fdtPath = fullfile(folder, fdtName);
        if ~isfile(fdtPath)
            error('Companion .fdt file not found: %s', fdtPath);
        end

        % Read dimensions
        if ~isfield(EEG, 'nbchan') || ~isfield(EEG, 'pnts')
            error('Need EEG.nbchan and EEG.pnts to read .fdt data.');
        end

        nbchan = double(EEG.nbchan);
        pnts   = double(EEG.pnts);

        if isfield(EEG, 'trials')
            trials = double(EEG.trials);
            if isempty(trials) || trials < 1
                trials = 1;
            end
        else
            trials = 1;
        end

        nExpected = nbchan * pnts * trials;

        fid = fopen(fdtPath, 'r', 'ieee-le');
        if fid == -1
            error('Could not open .fdt file: %s', fdtPath);
        end

        raw = fread(fid, inf, 'float32=>single');
        fclose(fid);

        if numel(raw) ~= nExpected
            error(['Size mismatch reading .fdt file.\n' ...
                   'Expected %d float32 values but found %d.\n' ...
                   'Check whether this .set/.fdt pair uses a different format.'], ...
                   nExpected, numel(raw));
        end

        data = reshape(raw, [nbchan, pnts, trials]);
        return
    end

    error('Unsupported EEG.data format in this .set file.');
end

function [delta, Info] = MDEAcorrected(Data, Stripesize, Rule, ST, EN, PLOT)
% MDEACORRECTED  Robust Modified Diffusion Entropy Analysis.
%
%   delta = MDEAcorrected(Data, Stripesize, Rule, ST, EN, PLOT)
%   [delta, Info] = MDEAcorrected(...)
%
% This revised version preserves the logic of the original MDEA function:
%   1) normalize Data to [0,1]
%   2) detect events when the signal changes amplitude stripe
%   3) construct a diffusion trajectory according to Rule
%   4) estimate Shannon entropy versus log10 diffusion lag
%   5) estimate delta as the slope over the fractional fit interval [ST,EN]
%
% INPUTS
%   Data       : numeric time series vector.
%   Stripesize : stripe width after normalization to [0,1].
%   Rule       :  1  -> +1 at each event and cumulative sum
%                -1  -> random +/-1 at each event and cumulative sum
%                 0  -> random +/-1 state between events and cumulative sum
%   ST, EN     : fractions of the lag-vector length, rounded to inclusive indices.
%                Example: ST=0.2, EN=0.8.
%   PLOT       : 1 to show the signal and MDEA entropy fit; 0 otherwise.
%
% OUTPUTS
%   delta      : estimated scaling exponent. NaN if it cannot be estimated.
%   Info       : optional diagnostics structure.
%
% Main corrections relative to the previous implementation:
%   * protects against constant, NaN/Inf, empty, and too-short inputs
%   * validates all analysis parameters
%   * avoids indexing errors when no events are detected
%   * uses only actually computed displacements (no zero padding)
%   * RETAINS legitimate zero displacements in the entropy distribution
%   * permits windows ending exactly at the last sample
%   * fixes Rule=0 initialization of the first state
%   * fits only finite entropy points and requires at least two points
%   * makes plotting safe for short lag vectors
%
% Reference:
% Mahmoodi, Korosh, et al. "Complexity synchronization: a measure of
% interaction between the brain, heart and lungs." Scientific Reports 13.1
% (2023): 11433.

%% Defaults for outputs

delta = NaN;
Info = struct('NormalizedData', [], ...
              'Event', [], ...
              'StartEvent', [], ...
              'Diff', [], ...
              'Lag', [], ...
              'LogLag', [], ...
              'Entropy', [], ...
              'FitMask', [], ...
              'FitLine', [NaN NaN], ...
              'R2', NaN, ...
              'NumEvents', 0, ...
              'NumFitPoints', 0);

%% Validate inputs

if nargin ~= 6
    error('MDEA requires exactly 6 inputs: Data, Stripesize, Rule, ST, EN, PLOT.');
end

if ~isnumeric(Data) || ~isvector(Data) || isempty(Data)
    error('Data must be a nonempty numeric vector.');
end

Data = double(Data(:));

if any(~isfinite(Data))
    warning('MDEA:NonFiniteData', 'Data contains NaN or Inf. Returning delta = NaN.');
    return;
end

if ~isscalar(Stripesize) || ~isfinite(Stripesize) || Stripesize <= 0 || Stripesize > 1
    error('Stripesize must be a finite scalar in the interval (0,1].');
end

if ~isscalar(Rule) || ~ismember(Rule, [-1 0 1])
    error('Rule must be exactly 1, -1, or 0.');
end

if ~isscalar(ST) || ~isscalar(EN) || ~isfinite(ST) || ~isfinite(EN) || ...
        ST < 0 || EN > 1 || ST >= EN
    error('ST and EN must satisfy 0 <= ST < EN <= 1.');
end

if ~isscalar(PLOT) || ~ismember(PLOT, [0 1])
    error('PLOT must be 0 or 1.');
end

LengthData = numel(Data);
if LengthData < 20
    warning('MDEA:TooShort', 'Data is too short for a stable MDEA estimate. Returning delta = NaN.');
    return;
end

%% Normalize Data to [0,1] robustly

xmin = min(Data);
xmax = max(Data);
xrange = xmax - xmin;

if xrange <= eps(max(abs([xmin xmax])))
    warning('MDEA:ConstantData', 'Data is constant or numerically constant. Returning delta = NaN.');
    return;
end

Data = (Data - xmin) ./ xrange;
Info.NormalizedData = Data;

%% Extract stripe-transition events
% One event is recorded whenever two adjacent samples belong to different
% stripes. This intentionally preserves the event definition in the original
% MDEA function: a transition counts as one event regardless of how many
% stripe boundaries are crossed between the two samples.

stripe = floor(Data ./ Stripesize);

Event = zeros(LengthData, 1);
Event(1) = 1;  % preserve original diffusion initialization
Event(2:end) = double(diff(stripe) ~= 0);

% StartEvent is the set of genuine stripe-transition times; Event(1)=1 is
% an initialization point and is intentionally not included here.
StartEvent = find(Event(2:end) == 1) + 1;

Info.Event = Event;
Info.StartEvent = StartEvent;
Info.NumEvents = numel(StartEvent);

if isempty(StartEvent)
    warning('MDEA:NoEvents', 'No stripe-transition events were detected. Returning delta = NaN.');
    return;
end

%% Construct diffusion trajectory

switch Rule
    case 1
        Diff = cumsum(Event);

    case -1
        State0 = zeros(LengthData, 1);
        eventIdx = find(Event == 1);
        signs = ones(numel(eventIdx),1);
        signs(rand(numel(eventIdx),1) >= 0.5) = -1;
        State0(eventIdx) = signs;
        Diff = cumsum(State0);

    case 0
        % Assign a random +/-1 state at each event, then hold that state
        % between events. The original code did not initialize State00(1),
        % causing an unintended leading zero state; that is corrected here.
        State0 = zeros(LengthData, 1);
        eventIdx = find(Event == 1);
        signs = ones(numel(eventIdx),1);
        signs(rand(numel(eventIdx),1) >= 0.5) = -1;
        State0(eventIdx) = signs;

        State00 = zeros(LengthData, 1);
        State00(1) = State0(1);
        for ee = 2:LengthData
            if State0(ee) == 0
                State00(ee) = State00(ee-1);
            else
                State00(ee) = State0(ee);
            end
        end
        Diff = cumsum(State00);
end

Info.Diff = Diff;

%% Evaluate Shannon entropy of diffusion displacements

ll = floor(log(LengthData) / log(1.2)) - 5;
if ll < 2
    warning('MDEA:TooFewLags', 'Too few diffusion lags are available. Returning delta = NaN.');
    return;
end

% Preserve the original logarithmic lag construction.
Delh = floor(1.2 .^ (1:ll));
Delh = Delh(Delh >= 1 & Delh < LengthData);

if numel(Delh) < 2
    warning('MDEA:TooFewLags', 'Too few unique diffusion lags are available. Returning delta = NaN.');
    return;
end

DE = nan(1, numel(Delh));
Ndisp = zeros(1, numel(Delh));

for q = 1:numel(Delh)
    del = Delh(q);

    % Only use event starts for which idx0+del is a valid Diff index.
    % This avoids zero-padding HH and keeps genuine zero displacements.
    validStarts = StartEvent(StartEvent + del <= LengthData);
    Ndisp(q) = numel(validStarts);

    if isempty(validStarts)
        continue;
    end

    XF = Diff(validStarts + del) - Diff(validStarts);
    XF = round(XF);  % diffusion displacements are integer-valued here

    if isempty(XF)
        continue;
    end

    xminXF = min(XF);
    xmaxXF = max(XF);
    binEdges = (xminXF - 0.5):(xmaxXF + 0.5);

    % histcounts requires at least two edges. A degenerate distribution has
    % Shannon entropy zero, which is a valid result rather than an error.
    if numel(binEdges) < 2
        DE(q) = 0;
        continue;
    end

    counts = histcounts(XF, binEdges);
    counts = counts(counts > 0);

    if isempty(counts)
        continue;
    end

    Pc = counts ./ sum(counts);
    DE(q) = -sum(Pc .* log10(Pc));
end

de = log10(double(Delh));

Info.Lag = Delh;
Info.LogLag = de;
Info.Entropy = DE;
Info.NumDisplacements = Ndisp;

%% Select fit region robustly

nLag = numel(de);
Starr = max(1, round(ST * nLag));
endd = min(nLag, round(EN * nLag));

% Preserve the fractional-index interpretation of ST and EN, but make sure
% the selected interval is valid and includes at least two candidate points.
if Starr >= endd
    Starr = max(1, floor(ST*nLag) + 1);
    endd = min(nLag, ceil(EN*nLag));
end

candidateMask = false(1,nLag);
if Starr <= endd
    candidateMask(Starr:endd) = true;
end
fitMask = candidateMask & isfinite(DE) & isfinite(de);

Info.FitMask = fitMask;
Info.NumFitPoints = sum(fitMask);

if sum(fitMask) < 2
    warning('MDEA:InsufficientFitPoints', ...
        'Fewer than two finite entropy points are available in the fit region. Returning delta = NaN.');
    return;
end

%% Linear fit to estimate delta

FitLine = polyfit(de(fitMask), DE(fitMask), 1);
delta = FitLine(1);
Info.FitLine = FitLine;

fitY = polyval(FitLine, de(fitMask));
y = DE(fitMask);
SSE = sum((y - fitY).^2);
SST = sum((y - mean(y)).^2);
if SST > 0
    Info.R2 = 1 - SSE/SST;
elseif SSE == 0
    Info.R2 = 1;
end

%% Optional plots

if PLOT == 1
    figure('Color','w');

    subplot(1,2,1)
    plot(Data ./ Stripesize, 'LineWidth', 1)
    xlabel('t')
    ylabel('Normalized X(t) / stripe size')
    title('Signal and stripe index scale')
    grid on

    subplot(1,2,2)
    plot(de, DE, '+', 'MarkerSize', 7, 'LineWidth', 1.2)
    hold on
    plot(de(fitMask), polyval(FitLine,de(fitMask)), 'r--', 'LineWidth', 1.5)
    xlabel('log_{10}(l)')
    ylabel('S(l)')
    title(sprintf('MDEA: \\delta = %.3f, R^2 = %.3f', delta, Info.R2))
    legend('Entropy', 'Linear fit', 'Location', 'northwest')
    grid on
end

end

function [delta,D]=musicCorrectedMDEAwindow(w,P,plotFlag)
% The ONLY scaling estimator is the user's corrected event-started MDEAcorrected function.
% Its Info structure supplies real fit R2 and stripe-transition event counts.
% Every diffusion displacement starts at a detected stripe-transition event.
if nargin<3,plotFlag=0;end
w=double(w(:));
D=struct('R2',NaN,'NumEvents',NaN,'events',zeros(numel(w),1));
delta=NaN;
if numel(w)<16 || any(~isfinite(w)) || max(w)==min(w)
    return;
end
try
    [delta,Info]=MDEAcorrected(w,P.StripeWidth,P.Rule,P.ST,P.EN,plotFlag);
    if isstruct(Info)
        if isfield(Info,'R2'), D.R2=Info.R2;end
        if isfield(Info,'NumEvents'), D.NumEvents=Info.NumEvents;end
        if isfield(Info,'Event') && ~isempty(Info.Event)
            D.events=Info.Event(:);
        end
    end
catch ME
    % Do not substitute another estimator if corrected MDEA cannot fit a window.
    if plotFlag==1
        warning('MDEAcorrected failed for sample plot: %s',ME.message);
    else
        persistent warned
        if isempty(warned),warned=false;end
        if ~warned
            warning('MDEAcorrected failed on a window: %s. Returning NaN.',ME.message);
            warned=true;
        end
    end
    delta=NaN;
end
if ~isscalar(delta)||~isreal(delta)||~isfinite(delta),delta=NaN;end
end

%% Study cohort and sensitivity checks

function music2_pilot(files,P,OUT)
% Numerical self-test and the original exploratory channel sweep.
music2_mdea_selftest(P,OUT);
if ~isfile(fullfile(OUT,'WINDOW_OVERLAP_SENSITIVITY','SWEEP_COMPLETE.txt'))
    music2_window_overlap_sweep(files,P,OUT);
    fid=fopen(fullfile(OUT,'WINDOW_OVERLAP_SENSITIVITY','SWEEP_COMPLETE.txt'),'w');
    fprintf(fid,'Completed channel sweep.');fclose(fid);
end
if P.InteractivePreviews
    [data,fs,~,loc]=read_set_file(fullfile(files(1).folder,files(1).name));
    ch=find(ismember(upper(string({loc.labels})),["F3","CZ","O1","FT7"]),1);
    if isempty(ch),ch=1;end
    [d,~]=musicCorrectedMDEAwindow(data(ch,1:round(P.WindowSeconds*fs)),P,1);
    assert(isfinite(d),'Invalid primary MDEA preview.');
    f=gcf;
    choice=questdlg('Continue with these fixed Music2 settings?', 'MDEA preview','Continue','Abort','Continue');
    if isgraphics(f),close(f);end
    assert(strcmp(choice,'Continue'),'Preview cancelled.');
end
end

function music2_mdea_selftest(P,OUT)
% Smoke test calls ONLY corrected MDEA, without assuming reconstructed outputs.
fs=512; n=round(60*fs); t=(0:n-1)/fs;
rng(240924,'twister');
x=sin(2*pi*9*t)+0.2*randn(size(t));
[d,q]=musicCorrectedMDEAwindow(x,P,0);
assert(isfinite(d),'Corrected MDEA self-test: no finite slope for 60-s synthetic signal.');
assert(numel(q.events)==n,'Corrected MDEA diagnostic event count length invalid.');
fid=fopen(fullfile(OUT,'MDEA_SELFTEST.txt'),'w');
fprintf(fid,'PASS: embedded MDEAcorrected synthetic 60-s numerical smoke test\n');
fprintf(fid,'MDEAcorrected(EEGwindow,%.2f,1,0.2,0.8,0); slope %.8g; genuine events %d\n',P.StripeWidth,d,q.NumEvents);
fprintf(fid,'Fit R2 from MDEAcorrected Info: %.8g; genuine stripe-transition events: %d\n',q.R2,q.NumEvents);
fprintf(fid,'NOTE: this 60-s test does NOT validate shorter 3.2/6.4/9.6-s geometry windows.\n');
fclose(fid);
end

%% EXPLORATORY WINDOW / OVERLAP SENSITIVITY DIAGNOSTIC
function music2_window_overlap_sweep(files,P,OUT)
% Pilot-only robustness study; NEVER optimizes the task significance of CS.
% Uses contiguous windows in a centered pilot segment for valid temporal QC.
% Earlier evenly-spaced subsampling invalidated lag-1 and step-change metrics.
% All primary estimates call corrected MDEA with the SAME (0.18,1,0.2,0.8,0) parameters.
% Event and entropy fit QC assess numerical stability, not physiological truth.
D=fullfile(OUT,'WINDOW_OVERLAP_SENSITIVITY'); if ~isfolder(D),mkdir(D);end
rng(P.SweepSeed,'twister');
fileIDs=music2_sweep_pick_files(files,P.SweepMaxFiles);
rows=cell(0,20); traces=struct([]); itr=0;
N=numel(fileIDs)*numel(P.SweepWindowSeconds)*numel(P.SweepOverlaps);
for f=1:numel(fileIDs)
 k=fileIDs(f); fn=fullfile(files(k).folder,files(k).name);
 try
  [data,fs,~,loc,~]=read_set_file(fn);
  if size(data,3)~=1,error('Epoched file; expected continuous EEG');end
  labels=string({loc.labels}); labels=labels(:);
  picks=nan(1,numel(P.SweepChannels));
  for c=1:numel(picks),z=find(strcmpi(labels,P.SweepChannels{c}),1);if ~isempty(z),picks(c)=z;end,end
  if sum(isfinite(picks))<3,error('Fewer than three pilot channels present');end
  fprintf('SENSITIVITY: %s, %d pilot channels, fs=%g\n',files(k).name,sum(isfinite(picks)),fs);
  for wi=1:numel(P.SweepWindowSeconds)
   for oi=1:numel(P.SweepOverlaps)
    winS=P.SweepWindowSeconds(wi); ov=P.SweepOverlaps(oi);
    nwin=round(winS*fs); step=max(1,round(nwin*(1-ov)));
    if size(data,2)<nwin,continue;end
    starts=1:step:(size(data,2)-nwin+1);
    % Retain CONSECUTIVE windows; nonadjacent subsampling corrupts lag-1
    % correlation, delta step-change, and circular-shift exclusion logic.
    % Use a centered segment of the same recording for all geometries.
    % Fixed common ~180-s midpoint segment; geometry changes number of points,
    % not the physical interval being examined. MaxWindows is no longer used.
    fullMid=(size(data,2)-1)/(2*fs);
    commonHalf=min(90,(size(data,2)/fs-P.SweepWindowSeconds(end))/2);
    allCenters=((starts-1)+(nwin-1)/2)/fs;
    starts=starts(abs(allCenters-fullMid)<=commonHalf);
    if numel(starts)<8,continue;end % insufficient consecutive windows for this pilot geometry
    centers=((starts-1)+(nwin-1)/2)/fs;
    dv=nan(numel(starts),numel(picks)); rv=dv; ev=dv;
    for c=1:numel(picks)
     if ~isfinite(picks(c)),continue;end
     x=double(data(picks(c),:,1));
     for z=1:numel(starts)
      [dv(z,c),q]=musicCorrectedMDEAwindow(x(starts(z):starts(z)+nwin-1),P);
      rv(z,c)=q.R2; ev(z,c)=q.NumEvents;
     end
    end
    for c=1:numel(picks)
     if ~isfinite(picks(c)),continue;end
     v=dv(:,c); good=isfinite(v); g=v(good);
     if numel(g)>2 && std(g)>0
      ac=music2_sweep_corr(g(1:end-1),g(2:end));
     else,ac=NaN;end
     if isfinite(ac), neff=numel(g)*(1-ac)/(1+ac);neff=min(numel(g),max(1,neff));
     else,neff=NaN;end
     % adjacent-window autocorrelation is not the same as statistical independence.
     % These are adjacent overlapping/nonoverlapping windows; report actual center gap.
     rows(end+1,:)={string(files(k).name),string(P.SweepChannels{c}),winS,ov,nwin,step, ...
      numel(starts),sum(good),mean(good),music2_sweep_mean(g),music2_sweep_std(g), ...
      music2_sweep_mean(rv(:,c)),music2_sweep_mean(ev(:,c)), ...
      music2_sweep_mean(ev(:,c))/winS,ac,neff, ...
      music2_sweep_mean(diff(centers)),music2_sweep_mean(abs(diff(g))), ...
      sum(g<0 | g>2),sum(rv(:,c)<.90 & isfinite(rv(:,c)))}; %#ok<AGROW>
    end
    % CS network fingerprint from the 4 scalp representatives; this is NOT
    % the manuscript's multi-electrode group-level CS network.
    itr=itr+1; traces(itr).File=string(files(k).name);
    traces(itr).WindowSeconds=winS;traces(itr).Overlap=ov;
    traces(itr).TimeSeconds=centers(:);traces(itr).Delta=dv;
    traces(itr).Labels=string(P.SweepChannels);
    traces(itr).CS=nan(4);traces(itr).SurrogateP=nan(4);
    for a=1:3
     for b=a+1:4
      aa=dv(:,a);bb=dv(:,b);ok=isfinite(aa)&isfinite(bb);
      aa=aa(ok);bb=bb(ok);
      if numel(aa)<12 || std(aa)==0 || std(bb)==0,continue;end
      rho=music2_sweep_spearman(aa,bb);
      traces(itr).CS(a,b)=rho;traces(itr).CS(b,a)=rho;
      if numel(aa)>=16
       null=nan(P.SweepNSurrogates,1);
       % shifts of >= max(3, ceil(window/median center gap)) samples
       minShift=max(3,ceil(winS/max(eps,music2_sweep_mean(diff(centers)))));
       allowed=minShift:(numel(bb)-minShift);
       if ~isempty(allowed)
        for q=1:numel(null)
         shift=allowed(randi(numel(allowed)));
         null(q)=abs(music2_sweep_spearman(aa,circshift(bb,shift)));
        end
        pval=(1+sum(null>=abs(rho)))/(numel(null)+1);
        traces(itr).SurrogateP(a,b)=pval;traces(itr).SurrogateP(b,a)=pval;
       end
      end
     end
    end
   end
  end
 catch ME
  fprintf(2,'SENSITIVITY FILE FAILED: %s : %s\n',files(k).name,ME.message);
 end
end
if isempty(rows),warning('No usable pilot electrodes. Continuing to the full montage.');return;end
T=cell2table(rows,'VariableNames',{'File','Channel','WindowSeconds','Overlap', ...
 'WindowSamples','StepSamples','NWindows','NFinite','FiniteFraction', ...
 'MeanDelta','SDDelta','MeanFitR2','MeanEvents','EventsPerSecond', ...
 'Lag1DeltaCorrelation','ApproxNeff','MeanCenterGapSeconds','MeanAbsStepDelta', ...
 'DeltaOutsideZeroTwo','FitsBelowR2_090'});
writetable(T,fullfile(D,'CHANNEL_WINDOW_QC.csv'));
nGeom=numel(P.SweepWindowSeconds)*numel(P.SweepOverlaps);
S=array2table(nan(nGeom,11),'VariableNames',{'WindowSeconds','Overlap', ...
    'NChannelFiles','MeanFiniteFraction','MeanFitR2','MedianDelta', ...
    'MeanWithinRecordingDeltaSD','MeanEventsPerSecond','MeanLag1Correlation', ...
    'MeanApproxNeff','MeanCenterGapSeconds'});
ix=0;
for w=P.SweepWindowSeconds
 for o=P.SweepOverlaps
  sub=T(T.WindowSeconds==w & T.Overlap==o,:);
  ix=ix+1; S.WindowSeconds(ix,1)=w;S.Overlap(ix,1)=o;
  S.NChannelFiles(ix,1)=height(sub);
  S.MeanFiniteFraction(ix,1)=music2_sweep_mean(sub.FiniteFraction);
  S.MeanFitR2(ix,1)=music2_sweep_mean(sub.MeanFitR2);
  S.MedianDelta(ix,1)=music2_sweep_median(sub.MeanDelta);
  S.MeanWithinRecordingDeltaSD(ix,1)=music2_sweep_mean(sub.SDDelta);
  S.MeanEventsPerSecond(ix,1)=music2_sweep_mean(sub.EventsPerSecond);
  S.MeanLag1Correlation(ix,1)=music2_sweep_mean(sub.Lag1DeltaCorrelation);
  S.MeanApproxNeff(ix,1)=music2_sweep_mean(sub.ApproxNeff);
  S.MeanCenterGapSeconds(ix,1)=music2_sweep_mean(sub.MeanCenterGapSeconds);
 end
end
writetable(S,fullfile(D,'GEOMETRY_SUMMARY.csv'));
% Preallocate the representative-channel CS table in one operation.
% This avoids MATLAB's warning about extending a table one variable at a time
% (which temporarily creates new rows without values for all existing variables).
nPairs=nchoosek(4,2);
nRows=numel(traces)*nPairs;
File=strings(nRows,1); WindowSeconds=nan(nRows,1); Overlap=nan(nRows,1);
NodeA=strings(nRows,1); NodeB=strings(nRows,1);
SpearmanDeltaCS=nan(nRows,1); CircularShiftP_Exploratory=nan(nRows,1);
cr=0;
for z=1:numel(traces)
 for a=1:3
  for b=a+1:4
   cr=cr+1;
   File(cr)=traces(z).File;
   WindowSeconds(cr)=traces(z).WindowSeconds;
   Overlap(cr)=traces(z).Overlap;
   NodeA(cr)=traces(z).Labels(a);
   NodeB(cr)=traces(z).Labels(b);
   SpearmanDeltaCS(cr)=traces(z).CS(a,b);
   CircularShiftP_Exploratory(cr)=traces(z).SurrogateP(a,b);
  end
 end
end
C=table(File,WindowSeconds,Overlap,NodeA,NodeB,SpearmanDeltaCS,CircularShiftP_Exploratory);
writetable(C,fullfile(D,'REPRESENTATIVE_CHANNEL_CS.csv'));
save(fullfile(D,'SWEEP_RAW.mat'),'P','T','S','C','traces','fileIDs','-v7.3');
% Main diagnostic: each point = a channel-recording, no optimization score.
f=figure('Visible','off','Color','w','Position',[100 100 1400 850]);
tiledlayout(2,2,'Padding','compact');
metrics={'FiniteFraction','MeanFitR2','SDDelta','ApproxNeff'};
labels={'Fraction finite delta','Mean entropy-fit R^2','Within-recording SD(delta)', ...
 'Approximate N effective (sampled series)'};
for m=1:4
 nexttile;hold on;
 for w=P.SweepWindowSeconds
  q=T(T.WindowSeconds==w,:);
  xx=q.Overlap+(w/9.6-0.5)*.055;
  plot(xx,q.(metrics{m}),'.','MarkerSize',11,'HandleVisibility','off');
  s=S(S.WindowSeconds==w,:);
  plot(s.Overlap,s.(music2_sweep_summary_field(metrics{m})),'-o','LineWidth',1.5, ...
   'DisplayName',sprintf('%g s',w));
 end
 xlabel('Window overlap');ylabel(labels{m});grid on;xticks(P.SweepOverlaps);
 if m==1,legend('Location','best');end
end
sgtitle('MDEA geometry sensitivity: numerical quality and temporal dependence');
music2_sweep_export(f,D,'01_QC_vs_window_overlap');close(f);
% Matched example trajectories for same file/channel across 9 geometries.
if ~isempty(traces)
 f=figure('Visible','off','Color','w','Position',[100 100 1500 1100]);
 tl=tiledlayout(3,3,'Padding','compact','TileSpacing','compact');
 first=traces(1).File;
 for wi=1:3
  for oi=1:3
   nexttile; idx=find([traces.WindowSeconds]==P.SweepWindowSeconds(wi) & ...
     [traces.Overlap]==P.SweepOverlaps(oi) & [traces.File]==first,1);
   if isempty(idx),continue;end
   plot(traces(idx).TimeSeconds,traces(idx).Delta(:,2),'k.-');grid on;
   xlabel('Time (s)');ylabel('delta');
   title(sprintf('%g s / %.0f%% overlap',P.SweepWindowSeconds(wi),100*P.SweepOverlaps(oi)));
  end
 end
 linkaxes(findall(f,'Type','axes'),'x');
 title(tl,['Same EEG file / F3, different window geometries: ' char(first)],'Interpreter','none');
 music2_sweep_export(f,D,'02_MATCHED_TRAJECTORIES');close(f);
end
% Representative-channel network matrices across geometries (descriptive).
if ~isempty(traces)
 f=figure('Visible','off','Color','w','Position',[100 100 1500 1050]);
 tl=tiledlayout(3,3,'Padding','compact','TileSpacing','compact');
 first=traces(1).File;
 for wi=1:3
  for oi=1:3
   nexttile; idx=find([traces.WindowSeconds]==P.SweepWindowSeconds(wi) & ...
     [traces.Overlap]==P.SweepOverlaps(oi) & [traces.File]==first,1);
   if isempty(idx),continue;end
   imagesc(abs(traces(idx).CS),[0 1]);axis square;
   xticks(1:4);yticks(1:4);xticklabels(P.SweepChannels);yticklabels(P.SweepChannels);
   title(sprintf('%g s / %.0f%%',P.SweepWindowSeconds(wi),100*P.SweepOverlaps(oi)));
  end
 end
 title(tl,['Representative-electrode |CS| sensitivity: ' char(first)],'Interpreter','none');
 colorbar;music2_sweep_export(f,D,'03_REPRESENTATIVE_CS_MAPS');close(f);
end
fid=fopen(fullfile(D,'INTERPRETATION_AND_LIMITATIONS.txt'),'w');
fprintf(fid,['EXPLORATORY PARAMETER ROBUSTNESS, NOT PARAMETER OPTIMIZATION.\n' ...
 'Primary geometry is 6.4 s / 50%%; all nine geometries are explored for sensitivity.\n' ...
 'Sensitivity: 3.2/6.4/9.6 s x 0/50/75%% overlap; up to %d recordings, centered common physical interval (max-window setting unused).\n' ...
 'Pilot channels: FT7 F3 C3 O1; NOT the full Frontal14 group averages.\n' ...
 'Windows in this pilot are consecutive and drawn from the recording midpoint.\n' ...
 'The CS maps here are representative-electrode diagnostics, NOT the published group-level networks.\n' ...
 'An R2 near one does not prove physiological origin; overlap can inflate apparent smoothness.\n' ...
 'Pilot results cannot establish best window size for all retained recordings or all music tasks.\n' ...
 'Lag-1 correlation and N_eff are heuristic, not formal independence tests.\n' ...
 'Surrogate p-values are exploratory circular shifts; do not use them to choose a favorable geometry.\n' ...
 'Delta values are NOT expected to be statistically independent across overlapped windows.\n' ...
 'To support physiology, also inspect artifacts, spectral confounds, test-retest and task replication.\n' ...
 'See APPROVED_PARAMETERS.mat for the fitted parameters.\n'], ...
 P.SweepMaxFiles);
fclose(fid);
fprintf('Sensitivity reports and PDF/JPG figures: %s\n',D);
end
function ids=music2_sweep_pick_files(files,n)
% Prefer Rest, coordinated rhythm, C&R and a second Rest context.
names=string({files.name}); ids=[];
for task=[0 1 2 0]
 mask=contains(names,sprintf('_T%02d_',task)); candidates=find(mask);
 candidates=candidates(~ismember(candidates,ids));
 if ~isempty(candidates),ids(end+1)=candidates(1);end %#ok<AGROW>
end
if numel(ids)<n
 for k=1:numel(files)
  if ~ismember(k,ids),ids(end+1)=k;end %#ok<AGROW>
  if numel(ids)>=n,break;end
 end
end
ids=ids(1:min(n,numel(ids)));
end
function field=music2_sweep_summary_field(metric)
switch metric
 case 'FiniteFraction',field='MeanFiniteFraction';
 case 'MeanFitR2',field='MeanFitR2';
 case 'SDDelta',field='MeanWithinRecordingDeltaSD';
 case 'ApproxNeff',field='MeanApproxNeff';
end
end
function music2_sweep_export(f,D,name)
exportgraphics(f,fullfile(D,[name '.pdf']),'ContentType','vector');
exportgraphics(f,fullfile(D,[name '.jpg']),'Resolution',300);
end

function [results,R,C,Craw,Cplv,Cspectral]=music2_cohort(files,P,OUT,progress)
% Recording-level signed CS and the original paired comparisons.
D=fullfile(OUT,'FULL_COHORT_ROBUSTNESS');if ~isfolder(D),mkdir(D);end
[~,names,edgeNames,edgeI,edgeJ]=music2_regions();
nGroups=numel(names); nEdges=numel(edgeNames);
geom=zeros(numel(P.SweepWindowSeconds)*numel(P.SweepOverlaps),2);k=0;
for w=P.SweepWindowSeconds,for o=P.SweepOverlaps
 k=k+1;geom(k,:)=[w o];
end,end
n=numel(files);results=cell(n,1);geomErrs=cell(n,1);

progress.beginStage(sprintf('Nine geometries, stripe %.2f',P.StripeWidth),30,n);
blocks=music2_map(files,@(file,k)cohortRecording(file,k,P,geom),fullfile(D,'CHECKPOINTS'),P.UseParallel,progress);
for k=1:n
    results{k}=blocks{k}.rows; geomErrs{k}=blocks{k}.warnings;
end
clear blocks
progress.beginStage(sprintf('Pairing tasks with Rest, stripe %.2f',P.StripeWidth),3,4);
% Always write diagnostics before deciding whether enough results exist.

allGeomErrs={};
for ii=1:n
 if ~isempty(geomErrs{ii}),allGeomErrs=[allGeomErrs;geomErrs{ii}(:)];end %#ok<AGROW>
end
if ~isempty(allGeomErrs)
 fid=fopen(fullfile(D,'GEOMETRY_AND_SURROGATE_WARNINGS.txt'),'w');fprintf(fid,'%s\n',allGeomErrs{:});fclose(fid);
end

% Stack the file-geometry blocks once, preserving original file and edge order.
blocks=vertcat(results{:});
blocks=blocks(~cellfun(@isempty,blocks));
if isempty(blocks),error('No recording met the window requirement. Inspect GEOMETRY_AND_SURROGATE_WARNINGS.txt.');end
a=vertcat(blocks{:});
nBlocks=numel(a); ne=nBlocks*nEdges;
file=reshape([a.File],[],1);
ws=reshape([a.WindowSeconds],[],1); ov=reshape([a.Overlap],[],1);
task=reshape([a.Task],[],1);
idx=repelem((1:nBlocks)',nEdges);
r=@(field)reshape(vertcat(a.(field)).',[],1);
nchan=vertcat(a.Channels);
firstCh=reshape(nchan(:,edgeI).',[],1);secondCh=reshape(nchan(:,edgeJ).',[],1);
rho=r('CS');
R=table(file(idx),repelem([a.Dyad]',nEdges),repelem([a.Musician]',nEdges),task(idx), ...
    ws(idx),ov(idx),repmat(string(edgeNames(:)),nBlocks,1),rho,abs(rho),r('P'), ...
    r('NullMean'),r('Null95'),repelem([a.NWindows]',nEdges),repelem([a.StepSeconds]',nEdges), ...
    firstCh,secondCh,r('OrdinaryEEG'),repelem([a.TemporalHFLogPower]',nEdges), ...
    r('NPaired'),r('NShifts'),r('Status'), ...
    'VariableNames',{'File','Dyad','Musician','Task','WindowSeconds','Overlap','Edge','SignedCS', ...
    'AbsCS','SurrogateP','NullMeanAbsCS','Null95AbsCS','NWindows','StepSeconds','ChannelsA', ...
    'ChannelsB','RawEEGPearson','TemporalHFLogPower','PairedWindows','FiniteShifts','ShiftStatus'});
ix=repelem((1:nBlocks)',nGroups);
samples=repelem([a.WindowSamples]',nGroups);
Q=table(file(ix),task(ix),ws(ix),ov(ix),repmat(string(names(:)),nBlocks,1), ...
    r('Channels'),r('FiniteFraction'),r('FitR2'),repelem([a.NWindows]',nGroups), ...
    r('MeanEvents'),samples,r('MeanEvents')./samples,r('DeltaSD'), ...
    'VariableNames',{'File','Task','WindowSeconds','Overlap','Group','NChannels', ...
    'FiniteFraction','MeanFitR2','NWindows','MeanEventsPerWindow','WindowSamples','EventFraction','DeltaSD'});
progress.update(1);
R.SurrogateQ=nan(height(R),1);
% Ten-edge FDR WITHIN each recording/geometry; missing/NaN edges excluded.
[~,~,ic]=unique(strcat(R.File,'|',string(R.WindowSeconds),'|',string(R.Overlap)));
for i=1:max(ic)
 idx=find(ic==i);R.SurrogateQ(idx)=music2_bh(R.SurrogateP(idx));
end
R.SurvivesShift=double(R.SurrogateQ<P.RobustAlpha);
R.SurvivesShift(~isfinite(R.SurrogateQ))=NaN; % unavailable is NOT a negative result
writetable(R,fullfile(D,'ALL_EDGES_ALL_GEOMETRIES.csv'));
writetable(Q,fullfile(D,'ALL_GROUP_QC.csv'));

% Explicit CS null-model summary: circularly shifted delta(t) preserves each
% trajectory's marginal/autocorrelation structure while disrupting alignment.
SNULL=music2_surrogate_null_summary(R,geom,edgeNames,P);
writetable(SNULL,fullfile(D,'CS_CIRCULAR_SHIFT_NULL_SUMMARY.csv'));

% Long-format PLV table: one row per file/geometry/edge/frequency band.
PLV=table();
keyNames={'File','Dyad','Musician','Task','WindowSeconds','Overlap','Edge'};
if P.RunPLVComparison
    nb=numel(P.PLVBandNames);
    PLV=R(repelem((1:ne)',nb),keyNames);
    PLV.Band=repmat(string(P.PLVBandNames(:)),ne,1);
    PLV.LowHz=repmat(P.PLVBands(:,1),ne,1);
    PLV.HighHz=repmat(P.PLVBands(:,2),ne,1);
    PLV.PLV=reshape(vertcat(a.PLV).',[],1);
    writetable(PLV,fullfile(D,'PLV_ALL_EDGES_ALL_GEOMETRIES.csv'));
end
SPEC=table();
if P.RunSpectralComparators
    selected=R.WindowSeconds==P.SpectralWindowSeconds & R.Overlap==P.SpectralWindowOverlap;
    S=vertcat(a.Spectral);
    SPEC=[R(selected,keyNames) array2table(S(selected,:), ...
        'VariableNames',{'Coherence830','ImagCoherence830','DebiasedWPLI830'})];
    writetable(SPEC,fullfile(D,'SPECTRAL_CONVENTIONAL_830_PRIMARY_GEOMETRY.csv'));
end
clear a blocks r
progress.update(2);
save(fullfile(D,'FULL_ROBUSTNESS.mat'),'R','Q','PLV','SPEC','SNULL','results','P','geom','geomErrs','-v7.3');

% PRIMARY Rest-referenced matched comparisons on SIGNED CS.
% Scientific estimand: DeltaCS = CS(task) - CS(rest).
% No task inference in the paper is based on |CS(task)|-|CS(rest)|.
C=music2_signed_cs_task_contrasts(R,geom,edgeNames,0);

writetable(C,fullfile(D,'SIGNED_CS_MATCHED_TASK_VS_REST_BY_GEOMETRY.csv'));

% Reviewer control retained: explicit circular-shift null model for whether
% observed CS magnitude exceeds chance alignment.  Absolute rho is used only
% as the TWO-SIDED null statistic; task effects above remain signed DeltaCS.
save(fullfile(D,'PAPER_CS_CONTROLS.mat'),'SNULL','-v7.3');

% Geometry-level robustness summary: direction and significance consistency.
GR = music2_geometry_effect_summary(C,edgeNames);
writetable(GR,fullfile(D,'TASK_EFFECT_GEOMETRY_ROBUSTNESS_SUMMARY.csv'));

% Separate complete-network sensitivity. The primary estimator uses paired available edges.
OM = music2_network_omnibus(R,geom,edgeNames,P);
writetable(OM,fullfile(D,'PAIRED_MUSICIAN_NETWORK_OMNIBUS.csv'));

% Conventional EEG comparator using the same matched Rest-vs-task design.
Craw = music2_raw_eeg_task_contrasts(R,geom,edgeNames);
writetable(Craw,fullfile(D,'RAW_EEG_MATCHED_TASK_VS_REST_BY_GEOMETRY.csv'));

% Frequency-specific PLV benchmark with the identical matched Rest-vs-task design.
Cplv=table();
if P.RunPLVComparison && ~isempty(PLV)
 Cplv=music2_plv_task_contrasts(PLV,geom,edgeNames,P.PLVBandNames);
 writetable(Cplv,fullfile(D,'PLV_MATCHED_TASK_VS_REST_BY_GEOMETRY.csv'));
end

% Supplementary 8-30 Hz coherence / imaginary coherence / debiased-wPLI
% benchmarks at the same PRIMARY 6.4-s/50%-overlap geometry as CS.
Cspectral=table();
if P.RunSpectralComparators && ~isempty(SPEC)
 Cspectral=music2_spectral_task_contrasts(SPEC,edgeNames,P);
 writetable(Cspectral,fullfile(D,'SPECTRAL_CONVENTIONAL_MATCHED_TASK_VS_REST.csv'));
end

progress.update(3);
% Symmetric cross-geometry agreement: all 36 unordered pairs, no anchor.
BP=table();
for g1=1:size(geom,1)
 for g2=g1+1:size(geom,1)
  a=R(R.WindowSeconds==geom(g1,1)&R.Overlap==geom(g1,2),:);
  b=R(R.WindowSeconds==geom(g2,1)&R.Overlap==geom(g2,2),:);
  ka=strcat(a.File,'|',a.Edge);kb=strcat(b.File,'|',b.Edge);
  [~,ia,ib]=intersect(ka,kb);x=a.AbsCS(ia);y=b.AbsCS(ib);
  good=isfinite(x)&isfinite(y);x=x(good);y=y(good);
  if numel(x)>=4,rc=music2_sweep_spearman(x,y);else,rc=NaN;end
  if isempty(x),mae=NaN;else,mae=mean(abs(x-y));end
  BP=[BP;table(geom(g1,1),geom(g1,2),geom(g2,1),geom(g2,2), ...
   numel(x),rc,mae,'VariableNames',{'WindowSeconds1','Overlap1', ...
   'WindowSeconds2','Overlap2','NMatchedEdges','SpearmanAgreement','MeanAbsWeightDifference'})]; %#ok<AGROW>
 end
end
writetable(BP,fullfile(D,'NETWORK_WEIGHT_ALL_36_GEOMETRY_PAIRS.csv'));
B=table();
for gi=1:size(geom,1)
 ix=(BP.WindowSeconds1==geom(gi,1)&BP.Overlap1==geom(gi,2)) | ...
    (BP.WindowSeconds2==geom(gi,1)&BP.Overlap2==geom(gi,2));
 z=BP(ix,:);
 if isempty(z)
  medR=NaN; medD=NaN;
 else
  medR=median(z.SpearmanAgreement,'omitnan');
  medD=median(z.MeanAbsWeightDifference,'omitnan');
 end
 B=[B;table(geom(gi,1),geom(gi,2),height(z),medR,medD, ...
  'VariableNames',{'WindowSeconds','Overlap','NPeerGeometries', ...
  'MedianSpearmanToOtherGeometries','MedianAbsWeightDifferenceToOtherGeometries'})]; %#ok<AGROW>
end
writetable(B,fullfile(D,'NETWORK_WEIGHT_SYMMETRIC_GEOMETRY_AGREEMENT.csv'));
% Reviewer audit: preserve denominator, failed/missing surrogates and matched coverage.
AUD=table();
for jj=1:size(geom,1)
 ix=R.WindowSeconds==geom(jj,1)&R.Overlap==geom(jj,2);
 zz=R(ix,:);
 AUD=[AUD;table(geom(jj,1),geom(jj,2),numel(unique(zz.File)),height(zz), ...
 sum(isfinite(zz.SignedCS)),sum(isfinite(zz.SurrogateP)),sum(zz.SurvivesShift==1), ...
 'VariableNames',{'WindowSeconds','Overlap','Files','EdgeRows','FiniteCS','TestableShifts','SignificantShifts'})]; %#ok<AGROW>
end
writetable(AUD,fullfile(D,'GEOMETRY_COMPLETENESS_AUDIT.csv'));
% Compare CS with conventional RAW EEG Pearson across matched recordings/edges.
V=table();
for jj=1:size(geom,1)
 zz=R(R.WindowSeconds==geom(jj,1)&R.Overlap==geom(jj,2),:);
 ok=isfinite(zz.AbsCS)&isfinite(zz.RawEEGPearson);
 if sum(ok)>=5,rval=music2_sweep_spearman(zz.AbsCS(ok),abs(zz.RawEEGPearson(ok)));else,rval=NaN;end
 V=[V;table(geom(jj,1),geom(jj,2),sum(ok),rval, ...
 'VariableNames',{'WindowSeconds','Overlap','NMatchedEdges','SpearmanAbsCSvsAbsRawEEG'})]; %#ok<AGROW>
end
writetable(V,fullfile(D,'CS_VS_CONVENTIONAL_EEG_CORRELATION.csv'));

progress.update(4);
end

function result=cohortRecording(file,fi,P,geom)
[montage,names,edgeNames,edgeI,edgeJ,minCh]=music2_regions();
nGroups=numel(names);nEdges=numel(edgeNames);
 localRows=cell(size(geom,1),1); localGeomErrs={};
  fn=fullfile(file.folder,file.name);
  [data,fs,~,loc,~]=read_set_file(fn);
  assert(size(data,3)==1,'Expected continuous EEG');
  lab=string({loc.labels});lab=lab(:);nS=size(data,2);
  assert(numel(lab)==size(data,1) && isscalar(fs) && isfinite(fs) && fs>60, ...
      'Invalid labels or sampling rate in %s',file.name);
  tok=regexp(file.name,'^D(\d+)_B(\d+)_T(\d+)_','tokens','once','ignorecase');
  assert(~isempty(tok),'Cannot parse dyad/participant/task from %s',file.name);
  dyad=str2double(tok{1});person=str2double(tok{2});task=str2double(tok{3});

  memo=cell(nGroups,1);
  for gi=1:size(geom,1)
    ws=geom(gi,1);ov=geom(gi,2);nw=round(ws*fs);step=max(1,round(nw*(1-ov)));
    if nS<nw
     localGeomErrs{end+1}=sprintf('%s | %g s / %g%%: recording shorter than window',file.name,ws,100*ov); %#ok<AGROW>
     continue;
    end
    starts=1:step:(nS-nw+1);nwin=numel(starts);
    if nwin<P.RobustMinSamples
     localGeomErrs{end+1}=sprintf('%s | %g s / %g%%: only %d windows (<%d)',file.name,ws,100*ov,nwin,P.RobustMinSamples); %#ok<AGROW>
     continue;
    end

    primary=(ws==P.WindowSeconds && ov==P.Overlap && abs(P.StripeWidth-.18)<1e-12);
    Slow=[]; inputs=cell(1,nGroups);
    if primary,Slow=nan(nwin,4,nGroups);end
    delta=nan(nwin,nGroups);nchan=zeros(1,nGroups);finitefrac=nan(1,nGroups);fitR2=nan(1,nGroups);meanEvents=nan(1,nGroups);deltaSD=nan(1,nGroups);
    ordinaryEEG=nan(1,nEdges);rawGroups=nan(nGroups,nS); temporalHFLogPower=NaN;
    nBands=size(P.PLVBands,1);
    plvEEG=nan(nEdges,nBands);
    % Columns: [coherence, absolute imaginary coherence, debiased wPLI].
    spectralEEG=nan(nEdges,3);
    for g=1:nGroups
     % strcmpi is intentionally used here instead of string/lower membership;
     % it is robust to char/string channel-label representations.
     idx=[];
     for cc=1:numel(montage{g})
      hit=find(strcmpi(cellstr(lab),montage{g}{cc}),1);
      if ~isempty(hit),idx(end+1)=hit;end %#ok<AGROW>
     end
     idx=unique(idx,'stable');
     nchan(g)=numel(idx);req=minCh(g);
     if numel(idx)<req,continue;end
     vals=nan(nwin,numel(idx));fits=nan(nwin,numel(idx));events=nan(nwin,numel(idx));
     % Rule 1 is deterministic. Reuse only exact matches of the sample indices
     % within a recording, stripe width, channel set and window duration.
     old=memo{g};
     if isempty(old)||old.nw~=nw
        old=struct('nw',nw,'starts',zeros(1,0),'vals',nan(0,numel(idx)), ...
            'fits',nan(0,numel(idx)),'events',nan(0,numel(idx)));
     end
     [hit,whichRow]=ismember(starts,old.starts);
     if any(hit)
        vals(hit,:)=old.vals(whichRow(hit),:);
        fits(hit,:)=old.fits(whichRow(hit),:);
        events(hit,:)=old.events(whichRow(hit),:);
     end
     fresh=find(~hit);
     for c=1:numel(idx)
      x=double(data(idx(c),:,1));
      for wi=fresh(:)'
       [vals(wi,c),diagnostic]=musicCorrectedMDEAwindow(x(starts(wi):starts(wi)+nw-1),P);
       fits(wi,c)=diagnostic.R2;events(wi,c)=diagnostic.NumEvents;
      end
     end
     memo{g}=struct('nw',nw,'starts',[old.starts starts(fresh)], ...
        'vals',[old.vals;vals(fresh,:)],'fits',[old.fits;fits(fresh,:)], ...
        'events',[old.events;events(fresh,:)]);
     if primary
      inputs{g}=struct('idx',idx,'labels',lab(idx),'vals',vals,'fits',fits,'events',events);
      Slow(:,:,g)=music2_slow_features(double(data(idx,:,1)),starts,nw,fs,vals);
     end
     delta(:,g)=mean(vals,2,'omitnan');
     % Store group-average continuous EEG for window-matched raw Pearson below.
     rawGroups(g,:)=mean(double(data(idx,:,1)),1,'omitnan');
     finitefrac(g)=mean(isfinite(vals(:)));
     fitR2(g)=mean(fits(:),'omitnan');meanEvents(g)=mean(events(:),'omitnan');
     deltaSD(g)=std(delta(:,g),'omitnan');
    end

    % Temporal high-frequency EEG power proxy (NOT measured EMG).
    % Use the cleaned Temporal regional signal (group 1) and compute
    % 30-45 Hz log10 power over the full recording. The same recording-level
    % value is attached to every edge row below so T-* task-minus-reference
    % contrasts can test whether temporal HF changes track CS changes.
    xt=rawGroups(1,:);
    okt=isfinite(xt);
    if sum(okt)>=max(100,round(2*fs)) && fs>2*45 && std(xt(okt))>0
     try
      % Fill any rare nonfinite samples before zero-phase filtering.
      if any(~okt),xt=fillmissing(xt,'linear','EndValues','nearest');end
      [bhf,ahf]=butter(4,[30 45]/(fs/2),'bandpass');
      xhf=filtfilt(bhf,ahf,double(xt));
      temporalHFLogPower=10*log10(mean(xhf.^2,'omitnan')+eps);
     catch MEhf
      temporalHFLogPower=NaN;
      localGeomErrs{end+1}=sprintf('%s | %g s / %g%% | temporal HF proxy: %s', ...
       file.name,ws,100*ov,MEhf.message); %#ok<AGROW>
     end
    end

    rho=nan(1,nEdges);pval=nan(1,nEdges);nullMean=nan(1,nEdges);null95=nan(1,nEdges);
    % Geometry-matched conventional comparator: calculate raw-EEG Pearson
    % within the SAME physical windows as MDEA; Fisher-z average across
    % windows, rather than a geometry-invariant full-recording correlation.
    for e0=1:nEdges
     a=rawGroups(edgeI(e0),:);b=rawGroups(edgeJ(e0),:);
     rw=nan(nwin,1);
     for jj=1:nwin
      ii=starts(jj):starts(jj)+nw-1;
      xx=a(ii);yy=b(ii);okraw=isfinite(xx)&isfinite(yy);
      if sum(okraw)>=20 && std(xx(okraw))>0 && std(yy(okraw))>0
       rw(jj)=corr(xx(okraw)',yy(okraw)','Type','Pearson');
      end
     end
     rw=rw(isfinite(rw));
     if ~isempty(rw)
      ordinaryEEG(e0)=tanh(mean(atanh(max(-1+1e-10,min(1-1e-10,rw)))));
     end
    end
    % Frequency-specific conventional phase synchronization (PLV).
    % For direct comparability, PLV uses the same five regional EEG signals
    % and exactly the same physical windows as this MDEA geometry. Each
    % regional signal is band-pass filtered over the full recording, Hilbert
    % phase is extracted, PLV is calculated within each window, and window
    % PLVs are averaged for the recording/edge/geometry.
    if P.RunPLVComparison
     for bb=1:nBands
      lo=P.PLVBands(bb,1); hi=P.PLVBands(bb,2);
      if hi >= fs/2
       localGeomErrs{end+1}=sprintf('%s | PLV %s skipped: upper band %.3g Hz >= Nyquist %.3g Hz', ...
        file.name,P.PLVBandNames{bb},hi,fs/2); %#ok<AGROW>
       continue;
      end
      try
       [bf,af]=butter(P.PLVFilterOrder,[lo hi]/(fs/2),'bandpass');
       phase=nan(nGroups,nS);
       for gg=1:nGroups
        xx=rawGroups(gg,:);
        if all(isfinite(xx)) && std(xx)>0
         xf=filtfilt(bf,af,double(xx));
         phase(gg,:)=angle(hilbert(xf));
        end
       end
       for e0=1:nEdges
        pa=phase(edgeI(e0),:); pb=phase(edgeJ(e0),:);
        pw=nan(nwin,1);
        for jj=1:nwin
         ii=starts(jj):starts(jj)+nw-1;
         dphi=pa(ii)-pb(ii); dphi=dphi(isfinite(dphi));
         if numel(dphi)>=20
          pw(jj)=abs(mean(exp(1i*dphi)));
         end
        end
        plvEEG(e0,bb)=mean(pw,'omitnan');
       end
      catch MEplv
       localGeomErrs{end+1}=sprintf('%s | %g s / %g%% | PLV %s: %s', ...
        file.name,ws,100*ov,P.PLVBandNames{bb},MEplv.message); %#ok<AGROW>
      end
     end
    end

    % Supplementary conventional spectral-connectivity controls from the
    % primary manuscript geometry (6.4 s / 50% overlap), matching CS and PLV.
    % The spectral estimator itself (2-s segments, 50% segment overlap) is unchanged.
    if P.RunSpectralComparators && ...
       abs(ws-P.SpectralWindowSeconds)<1e-9 && abs(ov-P.SpectralWindowOverlap)<1e-12
     for e0=1:nEdges
      a=rawGroups(edgeI(e0),:); b=rawGroups(edgeJ(e0),:);
      cw=nan(nwin,1); iw=nan(nwin,1); ww=nan(nwin,1);
      for jj=1:nwin
       ii=starts(jj):starts(jj)+nw-1;
       try
        [cw(jj),iw(jj),ww(jj)]=music2_spectral_pair_local( ...
         a(ii),b(ii),fs,P.SpectralBandHz,P.SpectralSegmentSec, ...
         P.SpectralSegmentOverlap,P.MinSpectralSegments);
       catch MEspec
        localGeomErrs{end+1}=sprintf('%s | %g s / %g%% | %s spectral comparator: %s', ...
         file.name,ws,100*ov,edgeNames{e0},MEspec.message); %#ok<AGROW>
       end
      end
      spectralEEG(e0,1)=mean(cw,'omitnan');
      spectralEEG(e0,2)=mean(iw,'omitnan');
      spectralEEG(e0,3)=mean(ww,'omitnan');
     end
    end

    status=repmat("available",1,nEdges);
    nPaired=zeros(1,nEdges);nShifts=zeros(1,nEdges);
    for e=1:nEdges
     x=delta(:,edgeI(e));y=delta(:,edgeJ(e));
     ok=isfinite(x)&isfinite(y);x=x(ok);y=y(ok);
     nPaired(e)=numel(x);
     if nchan(edgeI(e))<minCh(edgeI(e)) || nchan(edgeJ(e))<minCh(edgeJ(e))
      status(e)="ROI below channel threshold";continue
     elseif numel(x)<P.RobustMinSamples
      status(e)="too few paired finite windows";continue
     elseif std(x)==0 || std(y)==0
      status(e)="constant trajectory";continue
     end
     rho(e)=music2_sweep_spearman(x,y);

     % Surrogate failure must NOT erase the observed CS estimate.
     try
      minshift=max(3,ceil(P.RobustMinShiftSeconds/(step/fs)));
      % Circular shift k and N-k are both near-zero alignments when k is near
      % either endpoint.  Restrict shifts to [minshift, N-minshift].
      allowed=minshift:(numel(x)-minshift);
      status(e)="no eligible circular shifts";
      if numel(allowed)>=1 && P.RobustNSurrogates>0
       rs=RandStream('mt19937ar','Seed',P.RobustSeed+fi*100003+gi*1009+e);
       drawIdx=randperm(rs,numel(allowed),min(numel(allowed),P.RobustNSurrogates));
       shifts=allowed(drawIdx); % unique shifts: do not claim 2000 independent nulls if fewer exist
       null=nan(numel(shifts),1);
       for z=1:numel(shifts)
        null(z)=abs(music2_sweep_spearman(x,circshift(y,shifts(z))));
       end
       null=null(isfinite(null));
       nShifts(e)=numel(null);
       if ~isempty(null)
        status(e)="available";
        pval(e)=(1+sum(null>=abs(rho(e))))/(numel(null)+1);
        nullMean(e)=mean(null);
        null95(e)=prctile(null,95);
       end
      end
     catch MEshift
      status(e)="shift calculation failed";
      localGeomErrs{end+1}=sprintf('%s | %g s / %g%% | %s surrogate: %s', ...
       file.name,ws,100*ov,edgeNames{e},MEshift.message); %#ok<AGROW>
     end
    end

    localRows{gi}=struct('Dyad',dyad,'Musician',person,'Task',task,'File',string(file.name), ...
     'WindowSeconds',ws,'Overlap',ov,'CS',rho,'P',pval,'NullMean',nullMean, ...
     'Null95',null95,'Channels',nchan,'FiniteFraction',finitefrac,'FitR2',fitR2, ...
     'NWindows',nwin,'WindowSamples',nw,'StepSamples',step,'StepSeconds',step/fs,'Fs',fs,'Delta',delta,'MeanEvents',meanEvents,'DeltaSD',deltaSD, ...
     'OrdinaryEEG',ordinaryEEG,'PLV',plvEEG,'Spectral',spectralEEG,'TemporalHFLogPower',temporalHFLogPower);

    localRows{gi}.Slow=Slow;
    localRows{gi}.Inputs=inputs;
    localRows{gi}.NPaired=nPaired;
    localRows{gi}.NShifts=nShifts;
    localRows{gi}.Status=status;
  end
result.rows=localRows; result.warnings=localGeomErrs;
end

function v=music2_sweep_mean(x)
x=x(isfinite(x));if isempty(x),v=NaN;else,v=mean(x);end
end
function v=music2_sweep_median(x)
x=x(isfinite(x));if isempty(x),v=NaN;else,v=median(x);end
end
function v=music2_sweep_std(x)
x=x(isfinite(x));if numel(x)<2,v=NaN;else,v=std(x);end
end
function v=music2_sweep_corr(x,y)
x=x(:);y=y(:);good=isfinite(x)&isfinite(y);x=x(good);y=y(good);
if numel(x)<3||std(x)==0||std(y)==0,v=NaN;else,q=corrcoef(x,y);v=q(1,2);end
end
function v=music2_sweep_spearman(x,y)
x=x(:);y=y(:);good=isfinite(x)&isfinite(y);x=x(good);y=y(good);
if numel(x)<3||std(x)==0||std(y)==0,v=NaN;return;end
v=music2_sweep_corr(tiedrank(x),tiedrank(y));
end
function GR=music2_geometry_effect_summary(C,edgeNames)
% Symmetric summary: no direction, q, or effect is compared to one geometry.
GR=table();
for e=1:numel(edgeNames)
 for task=1:6
  z=C(C.Edge==edgeNames{e} & C.Task==task,:);
  zg=z(isfinite(z.MeanDeltaCS),:);n=height(zg);
  if n==0
   med=NaN;mn=NaN;mx=NaN;npos=0;nneg=0;nsig=0;nsigpos=0;nsigneg=0;dircons=NaN;
  else
   d=zg.MeanDeltaCS;med=median(d);mn=min(d);mx=max(d);
   npos=sum(d>0);nneg=sum(d<0);
   sig=isfinite(zg.QwithinEdge)&zg.QwithinEdge<.05;
   nsig=sum(sig);nsigpos=sum(sig&d>0);nsigneg=sum(sig&d<0);
   dircons=max(npos,nneg)/n;
  end
  GR=[GR;table(string(edgeNames{e}),task,n,med,mn,mx,npos,nneg,dircons, ...
   nsig,nsigpos,nsigneg,'VariableNames',{'Edge','Task','NGeometries', ...
   'MedianDeltaCS','MinDeltaCS','MaxDeltaCS','NPositive','NNegative', ...
   'DirectionConsistency','NFDRSignificant','NFDRSignificantPositive', ...
   'NFDRSignificantNegative'})]; %#ok<AGROW>
 end
end
end


function [c,ic,dw]=music2_spectral_pair_local(x,y,fs,band,segSec,overlap,minSegments)
% Exact spectral-control recipe carried forward from the older conventional
% connectivity benchmark.  Coherence is magnitude-squared coherence;
% imaginary coherence is absolute imaginary coherency; dwPLI is the
% debiased squared weighted phase-lag index and may be negative.
c=NaN;ic=NaN;dw=NaN;
x=double(x(:));y=double(y(:));n=min(numel(x),numel(y));seg=round(segSec*fs);
if n<seg||seg<16,return;end
step=max(1,round(seg*(1-overlap)));starts=1:step:(n-seg+1);
if numel(starts)<minSegments,return;end
nfft=2^nextpow2(seg);hz=(0:nfft/2)'*fs/nfft;
fidx=find(hz>=band(1)&hz<=band(2));if isempty(fidx),return;end
win=.5-.5*cos(2*pi*(0:seg-1)'/max(1,seg-1));
nf=numel(fidx);C=zeros(numel(starts),nf);A=zeros(numel(starts),nf);B=A;
valid=false(numel(starts),1);
for j=1:numel(starts)
 ii=starts(j):(starts(j)+seg-1);a=x(ii);b=y(ii);
 good=isfinite(a)&isfinite(b);if mean(good)<.99,continue;end
 if any(~isfinite(a)),a(~isfinite(a))=mean(a(isfinite(a)));end
 if any(~isfinite(b)),b(~isfinite(b))=mean(b(isfinite(b)));end
 a=(a-mean(a)).*win;b=(b-mean(b)).*win;
 X=fft(a,nfft);Y=fft(b,nfft);X=X(fidx);Y=Y(fidx);
 C(j,:)=(X.*conj(Y)).';A(j,:)=(abs(X).^2).';B(j,:)=(abs(Y).^2).';valid(j)=true;
end
if nnz(valid)<minSegments,return;end
C=C(valid,:);A=A(valid,:);B=B(valid,:);
cc=sum(C,1);den=sqrt(sum(A,1).*sum(B,1));good=den>eps;if ~any(good),return;end
c=mean(min(1,abs(cc(good)).^2./den(good).^2),'omitnan');
ic=mean(min(1,abs(imag(cc(good)))./den(good)),'omitnan');
im=imag(C);si=sum(im,1);sq=sum(im.^2,1);sa=sum(abs(im),1);d=sa.^2-sq;
v=good & d>eps;if any(v),dw=mean((si(v).^2-sq(v))./d(v),'omitnan');end
end

function Cspec=music2_spectral_task_contrasts(SPEC,edgeNames,P)
% Matched task-minus-Rest contrasts for the three supplementary spectral
% connectivity metrics. FDR family: six task contrasts within edge and metric.
metrics={'Coherence830','ImagCoherence830','DebiasedWPLI830'};
metricLabels={'Coherence 8-30 Hz','Absolute imaginary coherency 8-30 Hz','Debiased squared wPLI 8-30 Hz'};
Cspec=table();
for mm=1:numel(metrics)
 met=metrics{mm};
 for e=1:numel(edgeNames)
  for task=1:6
   rr=SPEC(abs(SPEC.WindowSeconds-P.SpectralWindowSeconds)<1e-9 & ...
    abs(SPEC.Overlap-P.SpectralWindowOverlap)<1e-12 & SPEC.Edge==edgeNames{e} & SPEC.Task==0,:);
   aa=SPEC(abs(SPEC.WindowSeconds-P.SpectralWindowSeconds)<1e-9 & ...
    abs(SPEC.Overlap-P.SpectralWindowOverlap)<1e-12 & SPEC.Edge==edgeNames{e} & SPEC.Task==task,:);
   idr=strcat(string(rr.Dyad),'_',string(rr.Musician));
   ida=strcat(string(aa.Dyad),'_',string(aa.Musician));
   [~,ir,ia]=intersect(idr,ida);
   x=rr.(met)(ir);y=aa.(met)(ia);ok=isfinite(x)&isfinite(y);x=x(ok);y=y(ok);
   if numel(x)>=5 && any(y~=x),p=signrank(y,x);else,p=NaN;end
   if isempty(x),md=NaN;else,md=mean(y-x);end
   Cspec=[Cspec;table(string(met),string(metricLabels{mm}),string(edgeNames{e}),task, ...
    numel(x),md,p,'VariableNames',{'Metric','MetricLabel','Edge','Task','NMatched','MeanDelta','P'})]; %#ok<AGROW>
  end
 end
end
Cspec.QwithinEdgeMetric=nan(height(Cspec),1);
for mm=1:numel(metrics)
 for e=1:numel(edgeNames)
  ix=Cspec.Metric==metrics{mm} & Cspec.Edge==edgeNames{e};
  Cspec.QwithinEdgeMetric(ix)=music2_bh(Cspec.P(ix));
 end
end
end

function Cplv=music2_plv_task_contrasts(PLV,geom,edgeNames,bandNames)
% Matched task-minus-Rest changes in conventional phase-locking value.
% FDR family: six task contrasts within each edge x frequency band x geometry.
Cplv=table();
for gi=1:size(geom,1)
 for bb=1:numel(bandNames)
  for e=1:numel(edgeNames)
   for task=1:6
    rr=PLV(PLV.WindowSeconds==geom(gi,1) & abs(PLV.Overlap-geom(gi,2))<1e-12 & ...
           PLV.Edge==edgeNames{e} & PLV.Band==bandNames{bb} & PLV.Task==0,:);
    aa=PLV(PLV.WindowSeconds==geom(gi,1) & abs(PLV.Overlap-geom(gi,2))<1e-12 & ...
           PLV.Edge==edgeNames{e} & PLV.Band==bandNames{bb} & PLV.Task==task,:);
    idr=strcat(string(rr.Dyad),'_',string(rr.Musician));
    ida=strcat(string(aa.Dyad),'_',string(aa.Musician));
    [~,ir,ia]=intersect(idr,ida);
    x=rr.PLV(ir); y=aa.PLV(ia);
    ok=isfinite(x)&isfinite(y); x=x(ok); y=y(ok);
    if numel(x)>=5 && any(y~=x), p=signrank(y,x); else, p=NaN; end
    if isempty(x),md=NaN;else,md=mean(y-x);end
    Cplv=[Cplv;table(geom(gi,1),geom(gi,2),string(edgeNames{e}),string(bandNames{bb}), ...
     task,numel(x),md,p,'VariableNames',{'WindowSeconds','Overlap','Edge','Band', ...
     'Task','NMatched','MeanDeltaPLV','P'})]; %#ok<AGROW>
   end
  end
 end
end
Cplv.QwithinEdgeBand=nan(height(Cplv),1);
for gi=1:size(geom,1)
 for bb=1:numel(bandNames)
  for e=1:numel(edgeNames)
   ix=Cplv.WindowSeconds==geom(gi,1) & abs(Cplv.Overlap-geom(gi,2))<1e-12 & ...
      Cplv.Edge==edgeNames{e} & Cplv.Band==bandNames{bb};
   Cplv.QwithinEdgeBand(ix)=music2_bh(Cplv.P(ix));
  end
 end
end
end

function Craw=music2_raw_eeg_task_contrasts(R,geom,edgeNames)
% Matched task-minus-Rest changes in absolute raw-EEG Pearson correlation.
Craw=table();
for gi=1:size(geom,1)
    for e=1:numel(edgeNames)
        for task=1:6
            rr=R(R.WindowSeconds==geom(gi,1) & R.Overlap==geom(gi,2) & ...
                 R.Edge==edgeNames{e} & R.Task==0,:);
            aa=R(R.WindowSeconds==geom(gi,1) & R.Overlap==geom(gi,2) & ...
                 R.Edge==edgeNames{e} & R.Task==task,:);
            idr=strcat(string(rr.Dyad),'_',string(rr.Musician));
            ida=strcat(string(aa.Dyad),'_',string(aa.Musician));
            [~,ir,ia]=intersect(idr,ida);
            x=abs(rr.RawEEGPearson(ir)); y=abs(aa.RawEEGPearson(ia));
            ok=isfinite(x)&isfinite(y); x=x(ok); y=y(ok);
            if numel(x)>=5 && any(y~=x), p=signrank(y,x); else, p=NaN; end
            if isempty(x), md=NaN; else, md=mean(y-x); end
            Craw=[Craw;table(geom(gi,1),geom(gi,2),string(edgeNames{e}),task,numel(x),md,p, ...
                'VariableNames',{'WindowSeconds','Overlap','Edge','Task','NMatched', ...
                'MeanDeltaAbsRawEEG','P'})]; %#ok<AGROW>
        end
    end
end
Craw.QwithinEdge=nan(height(Craw),1);
for gi=1:size(geom,1)
    for e=1:numel(edgeNames)
        ix=Craw.WindowSeconds==geom(gi,1) & Craw.Overlap==geom(gi,2) & Craw.Edge==edgeNames{e};
        Craw.QwithinEdge(ix)=music2_bh(Craw.P(ix));
    end
end
end

function q=music2_bh(p)
q=nan(size(p));ok=find(isfinite(p));if isempty(ok),return;end
[ps,order]=sort(p(ok));m=numel(ps);adj=ps.*m./(1:m)';
adj=flipud(cummin(flipud(adj)));adj=min(1,adj);
q(ok(order))=adj;
end
function S=music2_surrogate_null_summary(R,geom,edgeNames,P)
% Summarize the already-computed circular-shift CS null model.
S=table();
for gi=1:size(geom,1)
 for task=0:6
  for e=1:numel(edgeNames)
   z=R(R.WindowSeconds==geom(gi,1)&abs(R.Overlap-geom(gi,2))<1e-12 & R.Task==task & R.Edge==edgeNames{e},:);
   avail=isfinite(z.SurrogateP); pass=isfinite(z.SurrogateQ)&z.SurrogateQ<P.RobustAlpha;
   if any(avail), medp=median(z.SurrogateP(avail)); else, medp=NaN; end
   S=[S;table(geom(gi,1),geom(gi,2),task,string(edgeNames{e}),height(z),sum(avail),sum(pass), ...
    mean(pass(avail),'omitnan'),mean(z.AbsCS(avail),'omitnan'),mean(z.NullMeanAbsCS,'omitnan'),mean(z.Null95AbsCS,'omitnan'),medp, ...
    'VariableNames',{'WindowSeconds','Overlap','Task','Edge','NRows','NSurrogateAvailable','NSurviveFDR', ...
    'FractionSurviveFDR','MeanObservedAbsCS','MeanNullAbsCS','MeanNull95AbsCS','MedianSurrogateP'})]; %#ok<AGROW>
  end
 end
end
end

function C=music2_signed_cs_task_contrasts(R,geom,edgeNames,refTask)
% Matched contrasts in signed CS: CS(task)-CS(reference).
C=table();
for gi=1:size(geom,1),for e=1:numel(edgeNames),for task=1:6
 rr=R(R.WindowSeconds==geom(gi,1)&abs(R.Overlap-geom(gi,2))<1e-12&R.Edge==edgeNames{e}&R.Task==refTask,:);
 aa=R(R.WindowSeconds==geom(gi,1)&abs(R.Overlap-geom(gi,2))<1e-12&R.Edge==edgeNames{e}&R.Task==task,:);
 [~,ir,ia]=intersect(strcat(string(rr.Dyad),'_',string(rr.Musician)),strcat(string(aa.Dyad),'_',string(aa.Musician)));
 x=rr.SignedCS(ir);y=aa.SignedCS(ia);ok=isfinite(x)&isfinite(y);x=x(ok);y=y(ok);
 if numel(x)>=5&&any(y~=x),p=signrank(y,x);else,p=NaN;end
 if isempty(x),md=NaN;else,md=mean(y-x);end
 C=[C;table(geom(gi,1),geom(gi,2),string(edgeNames{e}),task,numel(x),md,p, ...
  'VariableNames',{'WindowSeconds','Overlap','Edge','Task','NMatched','MeanDeltaCS','P'})]; %#ok<AGROW>
end,end,end
C.QwithinEdge=nan(height(C),1);
for gi=1:size(geom,1),for e=1:numel(edgeNames)
 ix=C.WindowSeconds==geom(gi,1)&abs(C.Overlap-geom(gi,2))<1e-12&C.Edge==edgeNames{e};C.QwithinEdge(ix)=music2_bh(C.P(ix));
end,end
end

function OM=music2_network_omnibus(R,geom,edgeNames,P)
% Paired multivariate task-vs-Rest test on ten-edge signed-CS fingerprint.
% Unit of inference is the unique musician, NOT the overlapping delta window.
% Dyad 9 is excluded at file discovery. Inference assumes independent musicians.
% Complete ten-edge networks only: fixed dimension avoids changing edge set.
OM=table();
for gi=1:size(geom,1)
 w=geom(gi,1);o=geom(gi,2);
 z=R(R.WindowSeconds==w & abs(R.Overlap-o)<1e-12,:);
 for task=1:6
  rr=z(z.Task==0,:); aa=z(z.Task==task,:);
  contexts=unique(strcat(string(rr.Dyad),'_',string(rr.Musician)));
  d=nan(numel(contexts),numel(edgeNames)); ids=strings(numel(contexts),1);
  for ci=1:numel(contexts)
   cx=contexts(ci);ids(ci)=cx;
   for e=1:numel(edgeNames)
    ix=strcat(string(rr.Dyad),'_',string(rr.Musician))==cx & rr.Edge==edgeNames{e};
    iy=strcat(string(aa.Dyad),'_',string(aa.Musician))==cx & aa.Edge==edgeNames{e};
    if sum(ix)==1 && sum(iy)==1
     a=rr.SignedCS(ix);b=aa.SignedCS(iy);
     if isfinite(a)&&isfinite(b),d(ci,e)=b-a;end
    end
   end
  end
  valid=all(isfinite(d),2);d=d(valid,:);ids=ids(valid);
  assert(~any(startsWith(ids,"9_")),'Dyad 9 leaked into omnibus.');
  n=size(d,1);effect=NaN;stat=NaN;p=NaN;
  if n>=5 && any(d(:)~=0)
   effect=norm(mean(d,1));stat=effect^2;
   rs=RandStream('mt19937ar','Seed',P.OmnibusSeed+gi*101+task);
   nPerm=P.OmnibusPermutations;null=nan(nPerm,1);
   for b=1:nPerm
    signs=2*(rand(rs,n,1)>.5)-1;
    null(b)=sum(mean(d.*signs,1).^2);
   end
   p=(1+sum(null>=stat))/(nPerm+1);
  end
  OM=[OM;table(w,o,task,n,effect,stat,p, ...
   'VariableNames',{'WindowSeconds','Overlap','Task','NUniqueMusicians', ...
   'NormMeanDeltaCS','SquaredNetworkStatistic','PermutationP'})]; %#ok<AGROW>
 end
end
OM.QAcrossTasks=nan(height(OM),1);
for gi=1:size(geom,1)
 ix=OM.WindowSeconds==geom(gi,1)&abs(OM.Overlap-geom(gi,2))<1e-12;
 OM.QAcrossTasks(ix)=music2_bh(OM.PermutationP(ix));
end
end

function music2_audit(files,results,R,P,D)
% Reconcile the submitted manuscripts' denominators using actual input coverage.
[~,~,edges,I,J]=music2_regions();
n=numel(files);tasks=zeros(n,1);
for k=1:n
    t=regexp(files(k).name,'_T(\d+)_','tokens','once','ignorecase');
    tasks(k)=str2double(t{1});
end
summary=table();
for w=P.SweepWindowSeconds
    for o=P.SweepOverlaps
        for t=-1:6
            use=R.WindowSeconds==w & R.Overlap==o;
            if t>=0,use=use & R.Task==t;end
            z=R(use,:);
            expected=10*sum(t<0 | tasks==t);
            paired=isfinite(z.AbsCS)&isfinite(z.RawEEGPearson);
            shift=isfinite(z.SurrogateP);
            below=z.ShiftStatus=="ROI below channel threshold";
            few=z.ShiftStatus=="too few paired finite windows";
            flat=z.ShiftStatus=="constant trajectory";
            noShift=z.ShiftStatus=="no eligible circular shifts";
            failed=z.ShiftStatus=="shift calculation failed";
            absent=expected-height(z);
            assert(absent>=0 && expected==absent+sum(below|few|flat|noShift|failed)+sum(shift), ...
                'Mismatch in circular-shift denominator.');
            row=table(w,o,t,expected,height(z),absent,sum(below),sum(few),sum(flat), ...
                sum(noShift),sum(failed),sum(shift),sum(z.SurvivesShift==1), ...
                sum(isfinite(z.SignedCS)),sum(isfinite(z.SignedCS)&~isfinite(z.RawEEGPearson)),sum(paired), ...
                'VariableNames',{'WindowSeconds','Overlap','Task','ExpectedEdges','RecordedRows', ...
                'ShortRecordingEdges','ChannelThreshold','TooFewWindows','ConstantTrajectory', ...
                'NoAllowedShifts','ShiftErrors','TestableShifts','SurvivedBH','FiniteCS', ...
                'FiniteCSMissingRaw','MatchedRawAndCS'});
            summary=[summary;row]; %#ok<AGROW>
        end
    end
end
writetable(summary,fullfile(D,'EDGE_DENOMINATORS_BY_TASK.csv'));
a=summary(summary.Task==-1,:);b=summary(summary.Task==0,:);
primary=a.WindowSeconds==P.WindowSeconds & a.Overlap==P.Overlap;
fid=fopen(fullfile(D,'COVERAGE_NOTES.txt'),'w');
fprintf(fid,'Task -1 pools Rest (T00) and T01-T06. Task 0 is Rest alone. Each recording contributes up to ten edges per geometry.\n');
fprintf(fid,'All geometries including Rest   %d possible, %d tested, %d passed BH. Rest alone   %d tested.\n',sum(a.ExpectedEdges),sum(a.TestableShifts),sum(a.SurvivedBH),sum(b.TestableShifts));
fprintf(fid,'Primary pooled |CS| vs |Pearson r|   %d matched of %d possible recording-edge entries.\n',a.MatchedRawAndCS(primary),a.ExpectedEdges(primary));
fprintf(fid,'Threshold, paired-window, constant, shift eligibility and error columns are mutually exclusive reasons for missing tests. Short recordings have no geometry rows.\n');
fprintf(fid,'Raw comparisons require finite CS and Pearson r. Inspect ALL_EDGES_ALL_GEOMETRIES and ALL_GROUP_QC for individual records.\n');
fprintf(fid,'Counts use only the recordings supplied for each condition after cohort exclusions.\n');
fclose(fid);
% Use identical numbers of consecutive primary windows. Preserve any missing
% observations in their original positions. No resampling or concatenation.
records=cell(n,1); N=nan(n,1);step=N; win=N;
for k=1:n
    for gi=1:numel(results{k})
        u=results{k}{gi};
        if isempty(u)||u.WindowSeconds~=P.WindowSeconds||u.Overlap~=P.Overlap,continue;end
        records{k}=u; N(k)=u.NWindows;step(k)=u.StepSeconds;win(k)=u.WindowSamples/u.Fs;
    end
end
K=min(N,[],'omitnan');
assert(isfinite(K)&&K>=P.RobustMinSamples,'No primary series for common-length check.');
list=cell(n,1);
for k=1:n
    u=records{k};if isempty(u),continue;end
    r=nan(10,1);paired=zeros(10,1);
    for e=1:10
        xy=u.Delta(1:K,[I(e) J(e)]);keep=all(isfinite(xy),2);paired(e)=nnz(keep);
        if paired(e)<P.RobustMinSamples,continue;end
        z=xy(keep,:);
        if any(std(z,0,1)==0),continue;end
        r(e)=corr(z(:,1),z(:,2),'Type','Spearman');
    end
    list{k}=table(repmat(u.File,10,1),repmat(u.Dyad,10,1),repmat(u.Musician,10,1), ...
        repmat(u.Task,10,1),string(edges(:)),repmat(N(k),10,1),repmat(K,10,1), ...
        repmat(win(k)+(K-1)*step(k),10,1),paired,u.CS(:),r, ...
        'VariableNames',{'File','Dyad','Musician','Task','Edge','FullWindows', ...
        'FirstK','SecondsCovered','ValidFirstK','FullCS','TruncatedCS'});
end
T=vertcat(list{~cellfun(@isempty,list)});
writetable(T,fullfile(D,'COMMON_LENGTH_EDGES.csv'));
id=strcat(string(T.Dyad),"_",string(T.Musician));
key=id+"|"+T.Edge;
rest=find(T.Task==0);
[ok,ix]=ismember(key,key(rest));
keep=find(ok & T.Task~=0);
ref=rest(ix(keep));
A=T(keep,{'File','Task','Edge'});A.PersonID=id(keep);
A.FullDelta=T.FullCS(keep)-T.FullCS(ref);
A.TruncatedDelta=T.TruncatedCS(keep)-T.TruncatedCS(ref);
A.Matched=isfinite(A.FullDelta)&isfinite(A.TruncatedDelta);
writetable(A,fullfile(D,'COMMON_LENGTH_PAIRED_CHANGES.csv'));
S=table();
for t=1:6
    a=A(A.Task==t & A.Matched,:);
    people=unique(a.PersonID);v=nan(numel(people),2);
    for p=1:numel(people)
        rows=a.PersonID==people(p);
        v(p,:)=[mean(a.FullDelta(rows)) mean(a.TruncatedDelta(rows))];
    end
    diff=v(:,2)-v(:,1);
    row=table(t,K,numel(people),height(a),mean(v(:,1)),mean(v(:,2)),mean(diff),mean(abs(diff)), ...
        'VariableNames',{'Task','FirstK','NMusicians','NMatchedEdges','FullDeltaCS','TruncatedDeltaCS', ...
        'MeanTruncatedMinusFull','MeanAbsoluteDifference'});
    S=[S;row]; %#ok<AGROW>
end
writetable(S,fullfile(D,'COMMON_LENGTH_SENSITIVITY.csv'));
end

%% Musician-level inference

function music2_validation(M)
% Test each musical task against Rest using the original musician-level sign flips.
D=fullfile(M,'FULL_COHORT_ROBUSTNESS');
R=readtable(fullfile(D,'ALL_EDGES_ALL_GEOMETRIES.csv'));
C=readtable(fullfile(D,'SIGNED_CS_MATCHED_TASK_VS_REST_BY_GEOMETRY.csv'));
V=fullfile(M,'UNIFIED_PUBLICATION','STATISTICAL_VALIDATION');
if ~isfolder(V),mkdir(V);end
C.GlobalBH=final_bh(C.P); C.GlobalBY=min(1,C.GlobalBH*sum(1./(1:sum(isfinite(C.P)))));
C.GlobalBY(~isfinite(C.GlobalBH))=NaN;
writetable(C,fullfile(V,'GLOBAL_540_CONTRAST_FDR.csv'));
% VERIFIED COHORT: Dyad 9 excluded, with 8 dyads and 16 distinct musicians.
assert(~any(R.Dyad==9),'Dyad 9 leaked into statistical validation.');
contexts=unique(R(:,{'Dyad','Musician'}),'rows');
assert(height(contexts)==16,'Expected exactly 16 musician contexts after Dyad 9 exclusion.');
assert(numel(unique(contexts.Dyad))==8,'Expected exactly 8 dyads.');
K=contexts;
K.Context=strcat(string(K.Dyad),'_',string(K.Musician));
K.PersonID=strcat("P_D",string(K.Dyad),"_M",string(K.Musician));
assert(numel(unique(K.PersonID))==16,'Expected exactly 16 distinct musicians.');
writetable(K(:,{'Dyad','Musician','PersonID'}), ...
 fullfile(V,'MUSICIAN_ID_MAP_USED.csv'));
R.Context=strcat(string(R.Dyad),'_',string(R.Musician));
[tf,loc]=ismember(R.Context,K.Context);
assert(all(tf),'Missing musician identity mapping for one or more contexts.');
R.PersonID=K.PersonID(loc);
assert(numel(unique(R.PersonID))==16,'Participant count mismatch.');

taskNames={'Coordination','Call-and-response','Familiar','Unfamiliar','Improvisation','Listening'};
rng(260924,'twister');
X=R;
 X=X(abs(X.WindowSeconds-6.4)<1e-9 & abs(X.Overlap-.50)<1e-12,:);
 assert(~isempty(X),'Missing primary 6.4-second / 50%% geometry');
 X.Edge=string(X.Edge);
 X.Key=strcat(X.Context,'|',string(X.WindowSeconds),'|',string(X.Overlap),'|',X.Edge);
 ref=X(X.Task==0,:); a=X(X.Task~=0,:);
 [ok,idx]=ismember(a.Key,ref.Key);
 assert(all(ok),'Missing Rest for some task recordings.');
 a.DeltaCS=a.SignedCS-ref.SignedCS(idx);

[T,E,people]=music2_task_inference(a,V,taskNames);
n=numel(people);
  % Two-sided participant-level sign-flip p-values, followed by Holm.
  % One shared sign per musician across the six task contrasts preserves
  % their dependence. Each task's raw p uses its OWN null distribution;
  % Holm then controls the six-task family-wise error rate.
  obs=nan(1,6);for t=1:6,obs(t)=final_studentized(E(:,t));end
  nPerm=10000; nullT=nan(nPerm,6);
  for b=1:nPerm
   flip=2*(rand(n,1)>.5)-1;
   for t=1:6,nullT(b,t)=final_studentized(E(:,t).*flip);end
  end
  rawP=nan(6,1);
  for t=1:6
   if sum(isfinite(E(:,t)))>=8
    rawP(t)=(1+sum(abs(nullT(:,t))>=abs(obs(t))))/(nPerm+1);
   end
  end
  holmP=final_holm(rawP);
  result=table((1:6)',string(taskNames)',obs',rawP,holmP,holmP<.05, ...
   'VariableNames',{'Task','TaskLabel','ObservedT','RawPermutationP','HolmFWERP','SignificantHolm05'});
  writetable(result,fullfile(V,'PRIMARY_6p4s_50pct_NETWORK_SIX_TASK_HOLM.csv'));
  % Keep a human-readable primary result table with estimates, intervals,
  % raw and corrected p values in one CSV.
  current=T(abs(T.Stripe-.18)<1e-10,:);
  assert(height(current)==6,'Six task estimates expected for central stripe.');
  current.RawPermutationP=rawP;
  current.HolmFWERP=holmP;
  current.SignificantHolm05=holmP<.05;
  writetable(current,fullfile(V,'PRIMARY_6p4s_50pct_COMPLETE_PRIMARY_RESULTS.csv'));
writetable(T,fullfile(V,'PRIMARY_6p4s_50pct_CLUSTER_BOOTSTRAP_STRIPE_TASK_CI.csv'));

final_fdr_figure(C,V);
fid=fopen(fullfile(V,'STATISTICAL_VALIDATION_README.txt'),'w');
fprintf(fid,'Dyad 9 excluded entirely before processing; 8 dyads and 16 distinct musicians.\n');
fprintf(fid,'Pointwise BCa intervals use 5000 musician resamples per task. The original percentile limits are retained.\n');
fprintf(fid,'PRIMARY 6.4s/50%%: 10000 musician-level sign flips for raw two-sided task p-values; Holm-Bonferroni adjustment across six Rest-referenced tasks.\n');
fprintf(fid,'All 540 edge/task/geometry tests are exploratory robustness diagnostics, not primary inferential claims.\n');
fprintf(fid,'Holm correction applies to the six Rest contrasts at the primary geometry.\n');
fprintf(fid,'Permutation inference assumes participant-level sign symmetry under the null.\n');
fprintf(fid,'No inferential claims should be made from geometry-level counts alone.\n');
fclose(fid);
end
function t=final_studentized(x)
x=x(isfinite(x));
if numel(x)<8,t=NaN;
elseif std(x)==0
 if mean(x)==0,t=0;else,t=sign(mean(x))*Inf;end
else,t=mean(x)/(std(x)/sqrt(numel(x)));end
end

function q=final_holm(p)
% Holm step-down adjusted p-values; valid for dependent tests when each
% underlying p-value is valid. NaNs remain NaNs.
q=nan(size(p));valid=find(isfinite(p)&p>=0&p<=1);
if isempty(valid),return;end
[ps,ord]=sort(p(valid));m=numel(p);
qa=cummax(ps(:).*(m:-1:m-numel(ps)+1)');qa=min(1,qa);
q(valid(ord))=qa;
end

function q=final_bh(p)
q=nan(size(p));valid=find(isfinite(p)&p>=0&p<=1);if isempty(valid),return;end
[ps,ord]=sort(p(valid));m=numel(ps);
qs=flipud(cummin(flipud(ps(:).*m./(1:m)')));qs=min(1,qs);
q(valid(ord))=qs;
end

function final_fdr_figure(C,V)
f=figure('Visible','off','Color','w','Position',[100 100 1300 800]);
vals=[sum(C.QwithinEdge<.05),sum(C.GlobalBH<.05),sum(C.GlobalBY<.05)];
bar(vals);set(gca,'XTickLabel',{'Within-edge BH','Global BH','Global BY'},'FontSize',14);
ylabel('Significant contrasts (out of 540)','FontSize',16);
title('Multiple-comparison sensitivity across all edge/task/geometry tests','FontSize',17);
final_save_figure(f,V,'S07_GLOBAL_MULTIPLICITY');close(f);
end

function final_save_figure(f,V,name)
set(f,'Color','w','Renderer','painters');
axs=findall(f,'Type','axes');
for k=1:numel(axs)
 axs(k).FontSize=14;
 try,axs(k).XLabel.FontSize=16;end
 try,axs(k).YLabel.FontSize=16;end
 try,axs(k).Title.FontSize=17;end
end
exportgraphics(f,fullfile(V,[name '.pdf']),'ContentType','vector');
exportgraphics(f,fullfile(V,[name '.jpg']),'Resolution',600);
savefig(f,fullfile(V,[name '.fig']));
end

function [T,E,people] = music2_task_inference(a,V,taskNames)
% Summarize each task minus Rest for the contributing musicians.
% Input contains one DeltaCS per person, task and edge at 6.4 s / 50%.
% The caller seeds rng(260924,'twister') before this function. Preserve the
% original six sets of bootstrap draws for the subsequent sign-flip tests.
labels = string(taskNames(:));
people = unique(string(a.PersonID));
n = numel(people);
assert(n>=1 && n<=16 && numel(labels)==6,'Expected up to 16 musicians and six tasks.');
assert(all(ismember(a.Task,1:6)),'Only T01-T06 rows belong in the task table.');
[~,ip] = ismember(string(a.PersonID),people);
[edges,~,ie] = unique(string(a.Edge),'stable');
assert(numel(edges)==10,'Expected ten distinct ROI pairs at the primary geometry.');
idx = sub2ind([n 6 10],ip,a.Task,ie);
assert(numel(unique(idx))==numel(idx),'Duplicate person/task/edge at the primary geometry.');
D = nan(n,6,10);
D(idx) = double(a.DeltaCS);
D(~isfinite(D)) = NaN;
counts = sum(isfinite(D),3);
E = mean(D,3,'omitnan');

B = 5000;
Task = (1:6)';
T = table(.18*ones(6,1),Task,labels,sum(counts>0,1)',mean(E,1,'omitnan')', ...
    'VariableNames',{'Stripe','Task','TaskLabel','NPeople','MeanDeltaCS'});
T.MinEdges = nan(6,1);
T.MedianEdges = nan(6,1);
T.NComplete10 = sum(counts==10,1)';
fullMean = nan(6,1);
ci = intervalTable(6);
for t=1:6
    used = counts(:,t)>0;
    x = E(used,t);
    if ~isempty(x)
        T.MinEdges(t) = min(counts(used,t));
        T.MedianEdges(t) = median(counts(used,t));
    end
    if T.NComplete10(t)>0
        fullMean(t) = mean(E(counts(:,t)==10,t));
    end
    if numel(x)<8, continue; end
    % Same RNG order and same sample sizes as the original percentile CI.
    boots = nan(B,1);
    for b=1:B
        boots(b) = mean(x(randi(numel(x),numel(x),1)));
    end
    ci(t,:) = meanInterval(x,boots);
end
afterBootstrap = rng;
restore = onCleanup(@()rng(afterBootstrap)); %#ok<NASGU>
T = [T ci];
S = T(:,{'Task','TaskLabel','NPeople','MeanDeltaCS','MinEdges','MedianEdges','NComplete10'});
S.MeanComplete10 = fullMean;
S.CompleteMinusAvailable = fullMean-T.MeanDeltaCS;
writetable(S,fullfile(V,'PRIMARY_TEN_EDGE_SENSITIVITY.csv'));
writeMethods(V);
end

function T = intervalTable(n)
T = array2table(nan(n,6),'VariableNames',{'CI_Low','CI_High','Percentile_Low', ...
    'Percentile_High','BiasZ0','Acceleration'});
T.CIMethod = repmat("N below 8",n,1);
end

function I = meanInterval(x,boots)
% Pointwise BCa for the mean. Jackknife influences are proportional to
% x-mean(x), so the common (n-1) factor cancels in the acceleration.
I = intervalTable(1);
raw = prctile(boots,[2.5 97.5]);
I.Percentile_Low = raw(1);
I.Percentile_High = raw(2);
theta = mean(x);
if all(x==x(1))
    I.CI_Low = theta;
    I.CI_High = theta;
    I.CIMethod = "Degenerate";
    return
end
B = numel(boots);
% A permutation of the original sample is a tie even if summing in a
% different order changes the last floating-point bit of its mean.
tie = abs(boots-theta)<=32*eps(max(1,max(abs(x(:)))));
prob = (sum(boots<theta & ~tie)+.5*nnz(tie))/B;
prob = min(1-.5/B,max(.5/B,prob));
z0 = -sqrt(2)*erfcinv(2*prob);
d = x-theta;
acc = sum(d.^3)/(6*sum(d.^2)^1.5);
I.BiasZ0 = z0;
I.Acceleration = acc;
z = -sqrt(2)*erfcinv(2*[.025 .975]);
den = 1-acc*(z0+z);
adjusted = .5*erfc(-(z0+(z0+z)./den)/sqrt(2));
if any(~isfinite(adjusted)) || any(den<=0) || adjusted(1)>=adjusted(2)
    bounds = raw;
    I.CIMethod = "Percentile fallback";
else
    bounds = prctile(boots,100*adjusted);
    I.CIMethod = "BCa";
    if adjusted(1)<.5/B || adjusted(2)>1-.5/B
        I.CIMethod = "BCa at empirical limit";
    end
end
I.CI_Low = bounds(1);
I.CI_High = bounds(2);
end

function writeMethods(V)
fid = fopen(fullfile(V,'TASK_INFERENCE_METHODS.txt'),'w');
assert(fid>=0,'Could not save task inference methods.');
cleanup = onCleanup(@()fclose(fid)); %#ok<NASGU>
fprintf(fid,'%s\n', ...
    'All analyses here use stripe 0.18 and the primary 6.4 s windows with 50% overlap.', ...
    'Primary estimates average finite signed task-minus-Rest differences within musician, then give each contributing musician equal weight.', ...
    'PRIMARY_TEN_EDGE_SENSITIVITY repeats each mean among musicians with all ten paired edges. The difference is complete minus available.', ...
    'CI_Low and CI_High give pointwise 95% BCa intervals for means from 5,000 musician resamples. Percentile endpoints use the same draws.', ...
    'BiasZ0 counts ties at half weight, including roundoff within 32 eps at scale max(1,max(abs(x))).', ...
    'We limit the bias probability to [0.5/B, 1-0.5/B]. Acceleration uses leave-one-musician-out influences.', ...
    'CIMethod flags constant samples, endpoint limits and percentile fallback. Small samples can still give unstable coverage. Tests and intervals require n >= 8.', ...
    'The primary analysis uses twister seed 260924 for the bootstrap draws and subsequent sign flips.', ...
    'Each test compares one musical task with Rest. The six two-sided p values use a single Holm correction.', ...
    'Each iteration applies one shared random sign per musician across the six Rest-referenced changes.', ...
    'The 10,000 sign flips assume sign symmetry under the null. The confidence intervals are pointwise.', ...
    'All resampling treats musicians as independent. Fixed task order and shared performance conditions limit causal interpretation.');
end

%% Matched features and IAAFT diagnostics

function features = music2_slow_features(X,starts,nw,fs,vals)
% Window-level scalp features matched to the MDEA sample and channel masks.
% X is channels x samples. vals is windows x channels (channel-level delta).
% Columns: alpha and beta log power, spectral exponent proxy, short-scale DFA1.
n = numel(starts);
nc = size(X,1);
assert(isequal(size(vals),[n nc]),'MDEA window/channel dimensions differ from the EEG.');
assert(nw>=20 && fs>0 && all(starts>=1 & starts+nw-1<=size(X,2)), ...
    'Invalid slow-feature window geometry.');
F = nan(n,4,nc);
% Periodic Hann taper across the entire MDEA window. Zero padding only
% interpolates the spectrum. Power uses the standard one-sided PSD integral.
h = 0.5 - 0.5*cos(2*pi*(0:nw-1)'/nw);
nf = 2^nextpow2(nw);
df = fs/nf;
hz = (1:nf/2-1)'*df;
alpha = hz>=8 & hz<13;
beta = hz>=13 & hz<=30;
fitBand = hz>=4 & hz<=40 & ~alpha;
% DFA1 on a demeaned integrated profile. At 512 Hz, boxes span 16-256 samples.
scales = unique(round(fs*logspace(log10(1/32),log10(1/2),12)));
scales = scales(scales>=4 & scales<=floor(nw/8));
starts = starts(:)';
for c = 1:nc
    ii = find(isfinite(vals(:,c)));
    if isempty(ii), continue; end
    % Index a column vector, then reshape explicitly for the one-window case.
    x = double(X(c,:))';
    J = (0:nw-1)' + starts(ii);
    Y = reshape(x(J),nw,[]);
    good = all(isfinite(Y),1) & max(Y,[],1)>min(Y,[],1);
    ii = ii(good);
    if isempty(ii), continue; end
    Y = Y(:,good);
    Y = Y - mean(Y,1);
    Z = fft(h.*Y,nf,1);
    psd = (2/(fs*sum(h.^2))) * abs(Z(2:nf/2,:)).^2;
    if fs/2>13 && any(alpha)
        F(ii,1,c) = positiveLog10(df*sum(psd(alpha,:),1))';
    end
    if fs/2>30 && any(beta)
        F(ii,2,c) = positiveLog10(df*sum(psd(beta,:),1))';
    end
    if fs/2>40 && nnz(fitBand)>=8
        % This is a broad spectral slope. Remaining peaks can bias it.
        F(ii,3,c) = -columnSlopes(log10(hz(fitBand)),positiveLog10(psd(fitBand,:)));
    end
    if numel(scales)>=6
        F(ii,4,c) = dfa1(Y,scales);
    end
end
% Require exactly the channels that contributed to the ROI delta at each
% time point. A failed feature cannot silently change the ROI composition.
features = mean(F,3,'omitnan');
features(sum(isfinite(F),3)~=sum(isfinite(vals),2)) = NaN;
end

function v = positiveLog10(x)
x(~isfinite(x) | x<=0) = NaN;
v = log10(x);
end

function slope = columnSlopes(x,Y)
% One OLS slope per column, with intercept. All selected bins must be finite.
x = x(:)-mean(x);
slope = ((x'*Y)/(x'*x))';
end

function H = dfa1(Y,scales)
U = cumsum(Y,1);
n = size(U,1);
fluct = nan(numel(scales),size(U,2));
for s = 1:numel(scales)
    m = scales(s);
    k = floor(n/m);
    % Tile from both ends so a short remainder does not always lose the end.
    Z = reshape([U(1:m*k,:); U(n-m*k+1:n,:)],m,[]);
    t = (1:m)'-(m+1)/2;
    t = t/norm(t);
    residual = Z - mean(Z,1) - t*(t'*Z);
    mse = reshape(mean(residual.^2,1),2*k,[]);
    fluct(s,:) = sqrt(mean(mse,1));
end
H = columnSlopes(log10(scales(:)),positiveLog10(fluct));
end

function music2_slow_report(results,P,D,mainFolder)
if nargin<4,mainFolder='';end
% Compare signed CS with co-fluctuation of slower EEG features. Always
% re-estimate the target and comparison on one common recording/edge mask.
out = fullfile(D,'SLOW_COMPARATORS');
if ~isfolder(out), mkdir(out); end
features = ["AlphaLogPower","BetaLogPower","SpectralExponentProxy","DFA1","PowerAdjustedCS"];
[~,~,edge,i,j,~,roi] = music2_regions();
edge = string(edge);
roi = string(roi);
parts = cell(numel(results),1);
qc = cell(numel(results),1);
for f = 1:numel(results)
    fileRows = results{f};
    for g = 1:numel(fileRows)
        a = fileRows{g};
        if isempty(a) || abs(a.WindowSeconds-P.WindowSeconds)>1e-9 || abs(a.Overlap-P.Overlap)>1e-9
            continue
        end
        assert(isfield(a,'Slow') && isequal(size(a.Slow),[size(a.Delta,1),4,5]), ...
            'Missing or inconsistent slow-feature trajectories in %s. Recompute primary windows.',a.File);
        assert(isempty(parts{f}),'Duplicate primary geometry in %s.',a.File);
        assert(a.Dyad~=9,'Dyad 9 must be excluded before computing features.');
        qc{f} = table(repmat(string(a.File),5,1),roi(:),repmat(size(a.Delta,1),5,1), ...
            sum(isfinite(a.Delta),1)',reshape(sum(isfinite(a.Slow),1),4,5)', ...
            'VariableNames',{'File','ROI','TotalWindows','Delta','Valid'});
        parts{f} = slowRecording(a,i,j,edge,features,P.RobustMinSamples);
    end
end
ok = ~cellfun(@isempty,parts);
assert(any(ok),'No primary results for slow EEG comparison.');
R = vertcat(parts{ok});
Q = vertcat(qc{ok});
for k = 1:4
    Q.(char(features(k))) = Q.Valid(:,k);
end
Q.Valid = [];
writetable(Q,fullfile(out,'SLOW_ROI_WINDOW_COUNTS.csv'));
writetable(R,fullfile(out,'SLOW_RECORDING_EDGES.csv'));
A = matchRest(R);
writetable(A,fullfile(out,'SLOW_MATCHED_CHANGES.csv'));
[C,S,N] = summaries(A,edge,features);
writetable(C,fullfile(out,'SLOW_EDGE_TASK_MEANS.csv'));
writetable(S,fullfile(out,'SLOW_EFFECT_PATTERN.csv'));
writetable(N,fullfile(out,'SLOW_NETWORK_SUMMARY.csv'));
slowMethods(out,P);
if ~isfield(P,'GeneratePaperFigures') || P.GeneratePaperFigures
    plotComparison(C,S,N,features,P,out,mainFolder);
end
end

function R = slowRecording(a,i,j,edges,features,minSamples)
N = numel(edges)*numel(features);
File = repmat(string(a.File),N,1);
Dyad = repmat(double(a.Dyad),N,1);
Musician = repmat(double(a.Musician),N,1);
Task = repmat(double(a.Task),N,1);
Edge = strings(N,1);
Feature = Edge;
Status = Edge;
TotalWindows = repmat(size(a.Delta,1),N,1);
CSWindows = zeros(N,1);
MatchedWindows = zeros(N,1);
MatchedCS = nan(N,1);
Comparator = nan(N,1);
q = 0;
for e = 1:numel(edges)
    d = a.Delta(:,[i(e) j(e)]);
    for k = 1:numel(features)
        q = q+1;
        Edge(q) = edges(e);
        Feature(q) = features(k);
        CSWindows(q) = sum(all(isfinite(d),2));
        if k<5
            f = [a.Slow(:,k,i(e)),a.Slow(:,k,j(e))];
            minN = minSamples;
        else
            f = [a.Slow(:,1:2,i(e)),a.Slow(:,1:2,j(e))];
            minN = max(minSamples,12);
        end
        z = [d f];
        z = z(all(isfinite(z),2),:);
        MatchedWindows(q) = size(z,1);
        if size(z,1)<minN
            Status(q) = "Too few common windows";
            continue
        end
        if any(max(z,[],1)==min(z,[],1))
            Status(q) = "Constant trajectory";
            continue
        end
        r = tiedrank(z);
        if k<5
            c = slowRho(r(:,3:4));
        else
            % Partial Spearman correlation. Both endpoints use the SAME
            % four covariates and intercept, estimated within this recording.
            B = [ones(size(z,1),1) r(:,3:6)];
            if rank(B)<5
                Status(q) = "Rank-deficient power controls";
                continue
            end
            residual = r(:,1:2)-B*(B\r(:,1:2));
            if any(vecnorm(residual)<1e-9*vecnorm(r(:,1:2)))
                Status(q) = "No residual variance";
                continue
            end
            c = slowRho(residual);
        end
        MatchedCS(q) = slowRho(r(:,1:2));
        Comparator(q) = c;
        Status(q) = "OK";
    end
end
R = table(File,Dyad,Musician,Task,Edge,Feature,TotalWindows,CSWindows, ...
    MatchedWindows,MatchedCS,Comparator,Status);
end

function v = slowRho(r)
% Pearson on ranks or on their linear residuals. Constant inputs are undefined.
r = r-mean(r,1);
den = norm(r(:,1))*norm(r(:,2));
if den>0
    v = min(1,max(-1,(r(:,1)'*r(:,2))/den));
else
    v = NaN;
end
end

function A = matchRest(R)
person = "D"+string(R.Dyad)+"_B"+string(R.Musician);
key = person+"_"+R.Edge+"_"+R.Feature;
assert(numel(unique(key+"_T"+string(R.Task)))==height(R), ...
    'Multiple recordings for a musician/condition would change the matched means.');
base = find(R.Task==0);
task = find(R.Task>=1 & R.Task<=6);
[found,b] = ismember(key(task),key(base));
a = task(found);
b = base(b(found));
paired = R.Status(a)=="OK" & R.Status(b)=="OK";
a = a(paired);
b = b(paired);
A = R(a,{'Dyad','Musician','Task','Edge','Feature'});
A.PersonID = person(a);
A.TaskWindows = R.MatchedWindows(a);
A.RestWindows = R.MatchedWindows(b);
A.DeltaCS = R.MatchedCS(a)-R.MatchedCS(b);
A.DeltaComparator = R.Comparator(a)-R.Comparator(b);
end

function [C,S,N] = summaries(A,edges,features)
% Keep empty cells visible. A comparator can never borrow an unmatched CS mean.
labels = ["Coordination","Call-and-response","Familiar","Unfamiliar","Improvisation","Listening"];
[ee,tt,ff] = ndgrid(1:numel(edges),1:6,1:numel(features));
C = table(reshape(features(ff),[],1),reshape(edges(ee),[],1),tt(:), ...
    reshape(labels(tt),[],1),'VariableNames',{'Feature','Edge','Task','Condition'});
C.NMusicians = zeros(height(C),1);
C.MeanDeltaCS = nan(height(C),1);
C.MeanDeltaComparator = nan(height(C),1);
for c = 1:height(C)
    keep = A.Feature==C.Feature(c) & A.Task==C.Task(c) & A.Edge==C.Edge(c);
    C.NMusicians(c) = sum(keep);
    if any(keep)
        C.MeanDeltaCS(c) = mean(A.DeltaCS(keep));
        C.MeanDeltaComparator(c) = mean(A.DeltaComparator(keep));
    end
end
S = table(features(:),'VariableNames',{'Feature'});
S.NMatchedCells = zeros(height(S),1);
S.Spearman = nan(height(S),1);
S.MeanCellDeltaCS = nan(height(S),1);
S.MeanCellDeltaComparator = nan(height(S),1);
S.MinMusiciansPerCell = nan(height(S),1);
S.MaxMusiciansPerCell = nan(height(S),1);
for k = 1:height(S)
    rows = C(C.Feature==S.Feature(k) & C.NMusicians>0,:);
    S.NMatchedCells(k) = height(rows);
    if isempty(rows), continue; end
    S.MinMusiciansPerCell(k) = min(rows.NMusicians);
    S.MaxMusiciansPerCell(k) = max(rows.NMusicians);
    S.MeanCellDeltaCS(k) = mean(rows.MeanDeltaCS);
    S.MeanCellDeltaComparator(k) = mean(rows.MeanDeltaComparator);
    if height(rows)>=3
        S.Spearman(k) = slowRho(tiedrank([rows.MeanDeltaCS rows.MeanDeltaComparator]));
    end
end
N = C(1:numel(edges):end,{'Feature','Task','Condition'});
N.NMusicians = zeros(height(N),1);
N.MeanDeltaCS = nan(height(N),1);
N.MeanDeltaComparator = nan(height(N),1);
N.MinEdges = nan(height(N),1);
N.MaxEdges = nan(height(N),1);
for n = 1:height(N)
    B = A(A.Feature==N.Feature(n) & A.Task==N.Task(n),:);
    if isempty(B), continue; end
    [~,~,id] = unique(B.PersonID);
    counts = accumarray(id,1);
    N.NMusicians(n) = numel(counts);
    N.MinEdges(n) = min(counts);
    N.MaxEdges(n) = max(counts);
    N.MeanDeltaCS(n) = mean(accumarray(id,B.DeltaCS,[],@mean));
    N.MeanDeltaComparator(n) = mean(accumarray(id,B.DeltaComparator,[],@mean));
end
N.AdjustedMinusOriginal = nan(height(N),1);
k = N.Feature=="PowerAdjustedCS";
N.AdjustedMinusOriginal(k) = N.MeanDeltaComparator(k)-N.MeanDeltaCS(k);
end

function slowMethods(out,P)
fid = fopen(fullfile(out,'SLOW_METHODS.txt'),'w');
assert(fid>=0,'Cannot write slow comparison notes.');
done = onCleanup(@() fclose(fid)); %#ok<NASGU>
fprintf(fid,'Within-brain slow EEG comparators\n\n');
fprintf(fid,'Each feature uses the exact primary MDEA windows (%.1f s, %.0f%% overlap) and channel masks.\n',P.WindowSeconds,100*P.Overlap);
fprintf(fid,'Compute features on the original preprocessed EEG before per-window MDEA normalization.\n');
fprintf(fid,'Average channel features within each ROI at each time. If a contributing channel lacks\na feature, leave that ROI-feature window missing. Save window counts for each ROI.\n\n');
fprintf(fid,'Power uses a demeaned periodic-Hann periodogram across the full window. The FFT length\nis the next power of two. Sum one-sided PSD times bin width, then take log10 per channel.\n');
fprintf(fid,'Alpha includes 8 to <13 Hz. Beta includes 13 through 30 Hz.\n');
fprintf(fid,'The spectral proxy is minus the OLS slope of log10 PSD against log10 frequency\nfrom 4 to 40 Hz, excluding the alpha bins. Residual peaks can affect this estimate.\nIt does not separate periodic and aperiodic components.\n');
fprintf(fid,'DFA1 uses the integrated demeaned EEG, linear detrending in boxes tiled from both ends,\nand the log-log slope of RMS fluctuation across 12 logarithmically spaced scales\nfrom 1/32 to 1/2 second, rounded to distinct samples. Require at least four samples\nand eight boxes per scale and six scales. This slope describes the short fitted range.\n\n');
fprintf(fid,'Within each recording, compute Spearman correlations between ROIs on the same windows\nfor CS and its comparator. Require at least %d common windows.\n',P.RobustMinSamples);
fprintf(fid,'PowerAdjustedCS uses partial Spearman correlations of delta after linear regression\nof each ranked delta on an intercept and ranked alpha and beta power from both ROIs.\nRequire at least %d windows, full rank and nonzero residual variation.\n',max(12,P.RobustMinSamples));
fprintf(fid,'Subtract Rest from each task within musician and edge. Retain only pairs with both\nmeasures in both recordings. Each comparator has its own matched CS sample.\n');
fprintf(fid,'SLOW_EFFECT_PATTERN reports Spearman correlation across up to 60 finite, paired\nedge-by-task mean changes with equal cell weights. The cells share musicians and Rest.\nNo independence-based p values are computed.\n');
fprintf(fid,'SLOW_NETWORK_SUMMARY first averages the paired edges available for each musician,\nthen averages musicians equally. The adjustment is a descriptive sensitivity check.\nA remaining association cannot rule out other spectral effects or establish causation.\n');
end

function plotComparison(C,S,N,features,P,out,mainFolder)
titles = {'Alpha log power','Beta log power','Spectral exponent proxy','Short-scale DFA1','Power-adjusted CS'};
fig = figure('Visible','off','Color','white','Position',[80 80 1380 840],'Renderer','painters');
done = onCleanup(@() close(fig)); %#ok<NASGU>
layout = tiledlayout(fig,2,3,'TileSpacing','loose','Padding','loose');
vals = [0; C.MeanDeltaCS; C.MeanDeltaComparator];
vals = vals(isfinite(vals));
span = max(.05,max(vals)-min(vals));
lims = [min(vals)-.08*span max(vals)+.08*span];
blue = [0.06 .35 .55];
for k = 1:5
    ax = nexttile(layout);
    B = C(C.Feature==features(k) & C.NMusicians>0,:);
    plot(ax,lims,lims,':','Color',[.48 .48 .48],'LineWidth',1.1);
    hold(ax,'on');
    if ~isempty(B)
        scatter(ax,B.MeanDeltaCS,B.MeanDeltaComparator,29,blue,'filled');
    end
    xlim(ax,lims); ylim(ax,lims); axis(ax,'square');
    set(ax,'FontName','Arial','FontSize',12,'Box','off','TickDir','out');
    xlabel(ax,'Matched \Delta CS','FontSize',13);
    ylabel(ax,'Comparator change','FontSize',13);
    r = sprintf('%.2f',S.Spearman(k));
    if ~isfinite(S.Spearman(k)), r = 'undefined'; end
    title(ax,{titles{k},sprintf('Spearman \\rho = %s   (%d cells)',r,S.NMatchedCells(k))},'FontSize',14);
end
B = N(N.Feature==features(5),:);
ax = nexttile(layout);
h = bar(ax,1:6,[B.MeanDeltaCS B.MeanDeltaComparator],.86,'EdgeColor','none');
if ~any(B.NMusicians)
    text(ax,.5,.5,'No paired estimates','Units','normalized','HorizontalAlignment','center');
end
h(1).FaceColor = blue;
h(2).FaceColor = [.78 .36 .13];
set(ax,'XTick',1:6,'XTickLabel',{'Coord','Call','Fam','Unfam','Improv','Listen'}, ...
    'FontName','Arial','FontSize',12,'Box','off','TickDir','out');
xtickangle(ax,35);
ylabel(ax,'Mean network change','FontSize',13);
title(ax,{'Network means','Paired within musician'},'FontSize',14);
legend(ax,h,{'CS','Power-adjusted CS'},'Location','southoutside','Orientation','horizontal','Box','off','FontSize',11);
title(layout,sprintf('Task minus Rest at %.1f s and %.0f%% overlap',P.WindowSeconds,100*P.Overlap), ...
    'FontName','Arial','FontSize',17);
stem = fullfile(out,'SLOW_COMPARATORS');
exportgraphics(fig,[stem '.pdf'],'ContentType','vector');
dpi = 600;
if isfield(P,'PaperDPI'), dpi = P.PaperDPI; end
exportgraphics(fig,[stem '.jpg'],'Resolution',dpi);
if ~isempty(mainFolder)
    exportgraphics(fig,fullfile(mainFolder,'MAIN_FIGURES.pdf'),'ContentType','vector','Append',true);
    copyfile([stem '.pdf'],fullfile(mainFolder,'Fig08.pdf'));
    copyfile([stem '.jpg'],fullfile(mainFolder,'Fig08.jpg'));
    copyfile([stem '.pdf'],fullfile(mainFolder,'VECTOR_PDF','Fig08.pdf'));
    copyfile([stem '.jpg'],fullfile(mainFolder,'JPG_600DPI','Fig08.jpg'));
end
end

function T = music2_window_diagnostics(X,labels,starts,nw,fs,vals,fits,events,P,fi,file,task,g)
% Per-channel checks for the same windows that enter the primary CS analysis.
% X is channels x samples. The observed arrays are windows x channels.
% One independent stream per file and channel keeps parfor scheduling immaterial.
T = table();
if isempty(X) || isempty(starts), return; end
[~,~,~,~,~,~,letters] = music2_regions();
codes = string(letters);
nc = size(X,1);
starts = starts(:);
n = numel(starts);
N = n*nc;
R = P.IAAFTReplicates;
assert(ismember(g,1:5) && nc<=64 && numel(labels)==nc, 'Invalid ROI or electrode list.');
assert(isequal(size(vals),size(fits),size(events),[n,nc]), 'Inconsistent primary window data.');
assert(all(starts>=1 & starts+nw-1<=size(X,2)) && fs>0, 'Invalid window support.');
assert(P.Rule==1, 'The IAAFT diagnostic requires the deterministic Rule 1 estimator.');
assert(isscalar(R) && isfinite(R) && (R==0 || (R>=2 && R==fix(R))), ...
    'Use at least two IAAFT replicates, or zero for event diagnostics only.');
assert(P.IAAFTMaxIterations>=1 && isfinite(P.IAAFTMaxIterations) && ...
    P.IAAFTMaxIterations==fix(P.IAAFTMaxIterations), 'Invalid IAAFT iteration cap.');

valid = false(N,1);
seed = nan(N,1);
surr = nan(N,R);
quality = nan(N,6);
for c = 1:nc
    % Channel order follows the fixed montage, independent of the worker.
    key = mod(double(P.IAAFTSeed)+((fi-1)*5+(g-1))*64+c-1,2^32);
    rs = RandStream('mt19937ar','Seed',key);
    for w = 1:n
        row = (c-1)*n+w;
        seed(row) = key;
        x = double(X(c,starts(w):starts(w)+nw-1)).';
        if nw<20 || any(~isfinite(x)) || max(x)-min(x)<=eps(max(abs(x)))
            continue
        end
        valid(row) = true;
        if R==0 || ~isfinite(vals(row)), continue; end
        [Y,relerr,niter,status] = iaaftWindows(x,R,P.IAAFTMaxIterations,rs);
        quality(row,:) = [mean(relerr),max(relerr),mean(niter), ...
            nnz(status==1),nnz(status==2),nnz(status==3)];
        for b = 1:R
            surr(row,b) = MDEAcorrected(Y(:,b),P.StripeWidth,P.Rule,P.ST,P.EN,0);
        end
    end
end

% A failed input has no defined count. Event(1) initializes diffusion only.
transitions = double(events(:));
transitions(~valid) = NaN;
count = sum(isfinite(surr),2);
mu = nan(N,1);
sd = nan(N,1);
if R>0
    mu = mean(surr,2,'omitnan');
    sd = std(surr,0,2,'omitnan');
    sd(count<2) = NaN;
end
T = table(repmat(string(file),N,1),repmat(task,N,1),repmat(codes(g),N,1), ...
    repelem(string(labels(:)),n,1),repmat((1:n)',nc,1),repmat(starts,nc,1), ...
    repmat(nw,N,1),repmat(fs,N,1),valid,transitions,transitions/(nw/fs), ...
    vals(:),fits(:),seed,count,mu,sd,quality(:,1),quality(:,2),quality(:,3), ...
    quality(:,4),quality(:,5),quality(:,6), ...
    'VariableNames',{'File','Task','ROI','Channel','Window','StartSample', ...
    'WindowSamples','FsHz','ValidInput','Transitions','EventsPerSecond', ...
    'ObservedDelta','FitR2','StreamSeed','NFiniteIAAFT','MeanIAAFTDelta', ...
    'SDIAAFTDelta','MeanSpectrumError','MaxSpectrumError','MeanIterations', ...
    'NWithinTolerance','NFixedAboveTolerance','NAtLimitAboveTolerance'});
if R>0, T.IAAFTDelta = surr; end
end

function [Y,err,niter,status] = iaaftWindows(x,R,cap,rs)
% Iterative amplitude-adjusted Fourier transform. Alternate magnitude and
% rank projections, finishing on the exact empirical amplitude distribution.
n = numel(x);
mu = mean(x);
target = abs(fft(x-mu));
target(1) = 0;
ref = norm(target);
amplitudes = sort(x);
[~,perm] = sort(rand(rs,n,R),1);
Y = x(perm);
err = nan(1,R);
niter = zeros(1,R);
status = zeros(1,R);
Z = fft(Y-mu,[],1);
for it = 1:cap
    j = find(status==0);
    k = numel(j);
    if k==0, break; end
    F = Z(:,j);
    mag = abs(F);
    phase = F./max(mag,realmin);
    phase(mag==0) = 1;
    projected = real(ifft(target.*phase,[],1));
    [~,rankOrder] = sort(projected,1);
    new = zeros(n,k);
    linearIndex = rankOrder + n*(0:k-1);
    new(linearIndex(:)) = repmat(amplitudes,k,1);
    fixed = all(new==Y(:,j),1);
    Y(:,j) = new;
    F = fft(new-mu,[],1);
    F(1,:) = 0;
    Z(:,j) = F;
    err(j) = sqrt(sum((abs(F)-target).^2,1))/ref;
    niter(j) = it;
    status(j(fixed)) = 2;
    status(j(err(j)<=0.01)) = 1;
end
status(status==0) = 3;
end

function music2_write_window_diagnostics(noiseByFile,P,D)
% Collate independently computed primary-geometry diagnostics on the client.
% Accept cells of tables, or a nested group cell per file. Missing ROIs are skipped.
out = fullfile(D,'MDEA_WINDOW_DIAGNOSTICS');
if ~isfolder(out), mkdir(out); end
if ~iscell(noiseByFile), noiseByFile = {noiseByFile}; end
R = P.IAAFTReplicates;
[~,~,~,~,~,~,letters] = music2_regions();
codes = string(letters);
path = fullfile(out,'CHANNEL_WINDOWS.csv');
series = cell(numel(noiseByFile),1);
windowStats = cell(size(series));
grids = zeros(0,2);
saved = 0;
for fi = 1:numel(noiseByFile)
    A = noiseByFile{fi};
    if iscell(A)
        A = A(~cellfun(@isempty,A));
        if isempty(A), continue; end
        A = vertcat(A{:});
    end
    if isempty(A), continue; end
    assert(istable(A) && numel(unique(A.File))==1,'Expected one recording per file entry.');
    if R>0
        assert(ismember('IAAFTDelta',A.Properties.VariableNames) && ...
            size(A.IAAFTDelta,2)==R,'IAAFT replicate count differs from the checkpoint.');
    end
    if saved==0
        writetable(A,path);
    else
        writetable(A,path,'WriteMode','append','WriteVariableNames',false);
    end
    saved = saved+1;
    grids = unique([grids; double(A.WindowSamples(1)),double(A.FsHz(1))],'rows');
    [found,roiIndex] = ismember(A.ROI,codes);
    assert(all(found),'Unexpected ROI in MDEA diagnostics.');
    windowStats{fi} = [roiIndex,A.Transitions,A.ObservedDelta,A.FitR2,A.NFiniteIAAFT, ...
        A.MeanSpectrumError,A.MaxSpectrumError,A.NWithinTolerance, ...
        A.NFixedAboveTolerance,A.NAtLimitAboveTolerance];
    groups = cell(5,1);
    for g = unique(roiIndex(:))'
        groups{g} = seriesSpread(A(roiIndex==g,:),R);
    end
    series{fi} = vertcat(groups{~cellfun(@isempty,groups)});
end
if saved==0
    warning('music2:EmptyWindowAudit','No primary window diagnostics are available.');
    return
end
S = vertcat(series{~cellfun(@isempty,series)});
W = vertcat(windowStats{:});
writetable(S,fullfile(out,'SERIES_SPREAD.csv'));
writetable(summarizeWindows(W,codes),fullfile(out,'WINDOW_SUMMARY.csv'));
writetable(summarizeSeries(S,codes),fullfile(out,'SPREAD_SUMMARY.csv'));
writetable(lagGrid(grids,P),fullfile(out,'LAG_GRID.csv'));
writeNotes(out,P,saved,numel(noiseByFile));
end

function T = seriesSpread(A,R)
% Keep exactly the contributing observed channels at each time point.
labels = unique(A.Channel,'stable');
[~,c] = ismember(A.Channel,labels);
n = max(A.Window);
nc = numel(labels);
idx = sub2ind([n nc],A.Window,c);
assert(numel(unique(idx))==n*nc && numel(idx)==n*nc,'Incomplete channel/window indexing.');
x = nan(n,nc);
x(idx) = A.ObservedDelta;
x(~isfinite(x)) = NaN;
Z = nan(n*nc,R);
if R>0
    Z(idx,:) = A.IAAFTDelta;
    Z(~isfinite(x(:)),:) = NaN;
end
Z = reshape(Z,n,nc,R);
roi = mean(x,2,'omitnan');
roiZ = nan(n,R);
if R>0
    expected = sum(isfinite(x),2);
    received = reshape(sum(isfinite(Z),2),n,R);
    roiZ = reshape(mean(Z,2,'omitnan'),n,R);
    roiZ(received~=expected | expected==0) = NaN;
end
rows = nan(nc+1,9);
for i = 1:nc
    rows(i,:) = spread(x(:,i),reshape(Z(:,i,:),n,R));
end
rows(end,:) = spread(roi,roiZ);
T = table(repmat(A.File(1),nc+1,1),repmat(A.Task(1),nc+1,1), ...
    repmat(A.ROI(1),nc+1,1),[repmat("Channel",nc,1);"ROI"],[labels;A.ROI(1)], ...
    'VariableNames',{'File','Task','ROI','Level','Series'});
T = [T,array2table(rows,'VariableNames',{'NWindows','NObserved','NMatched', ...
    'ObservedSDAll','ObservedSDMatched','WithinWindowIAAFTSD','TrajectoryIAAFTSD', ...
    'WithinVarianceRatio','TrajectoryVarianceRatio'})];
end

function z = spread(x,Z)
observed = isfinite(x);
z = [numel(x),nnz(observed),0,nan(1,6)];
if nnz(observed)>=2, z(4) = std(x(observed)); end
if size(Z,2)<2, return; end
keep = observed & all(isfinite(Z),2);
z(3) = nnz(keep);
if z(3)<2, return; end
Z = Z(keep,:);
v = var(x(keep));
within = mean(var(Z,0,2));
trajectory = mean(var(Z,0,1));
z(5:7) = sqrt([v,within,trajectory]);
if v>0, z(8:9) = [within,trajectory]/v; end
end

function T = summarizeWindows(W,codes)
rows = nan(6,17);
for g = 0:5
    a = W(g==0 | W(:,1)==g,:);
    e = a(isfinite(a(:,2)),2);
    q = nan(1,5);
    if ~isempty(e), q = [min(e),reshape(prctile(e,[25 50 75]),1,3),max(e)]; end
    worst = NaN;
    if any(isfinite(a(:,7))), worst = max(a(:,7),[],'omitnan'); end
    rows(g+1,:) = [size(a,1),numel(e),nnz(isfinite(a(:,3))),q, ...
        median(a(:,4),'omitnan'),sum(a(:,5)),sum(a(:,8:10),1,'omitnan'), ...
        mean(a(:,6),'omitnan'),worst,mean(e),median(a(:,3),1,'omitnan')];
end
T = [table(["All",codes]','VariableNames',{'ROI'}),array2table(rows, ...
    'VariableNames',{'NChannelWindows','NValidCounts','NObservedDelta','MinEvents', ...
    'Q1Events','MedianEvents','Q3Events','MaxEvents','MedianFitR2','NFiniteIAAFT', ...
    'NWithinTolerance','NFixedAboveTolerance','NAtLimitAboveTolerance', ...
    'MeanSpectrumError','MaxSpectrumError','MeanEvents','MedianObservedDelta'})];
end

function T = summarizeSeries(S,codes)
T = table();
for level = ["Channel","ROI"]
    rows = nan(6,8);
    for g = 0:5
        idx = S.Level==level;
        if g>0, idx = idx & S.ROI==codes(g); end
        a = S(idx,:);
        paired = a.NMatched>=2;
        metrics = a{paired,{'ObservedSDMatched','WithinWindowIAAFTSD', ...
            'TrajectoryIAAFTSD','WithinVarianceRatio','TrajectoryVarianceRatio'}};
        medians = nan(1,5);
        if any(paired), medians = median(metrics,1,'omitnan'); end
        rows(g+1,:) = [height(a),nnz(paired),nnz(isfinite(a.WithinVarianceRatio)),medians];
    end
    part = [table(repmat(level,6,1),["All",codes]','VariableNames',{'Level','ROI'}), ...
        array2table(rows,'VariableNames',{'NSeries','NMatchedSeries','NVarianceRatios', ...
        'MedianObservedSD','MedianWithinWindowIAAFTSD','MedianTrajectoryIAAFTSD', ...
        'MedianWithinVarianceRatio','MedianTrajectoryVarianceRatio'})];
    T = [T;part]; %#ok<AGROW>
end
end

function T = lagGrid(grids,P)
% Mirror the one-based candidate indices in MDEAcorrected before finite filtering.
T = table();
for i = 1:size(grids,1)
    n = grids(i,1);
    fs = grids(i,2);
    lag = floor(1.2.^(1:(floor(log(n)/log(1.2))-5)))';
    lag = lag(lag>=1 & lag<n);
    L = numel(lag);
    idx = (1:L)';
    first = max(1,round(P.ST*L));
    last = min(L,round(P.EN*L));
    if first>=last
        first = max(1,floor(P.ST*L)+1);
        last = min(L,ceil(P.EN*L));
    end
    part = table(repmat(n,L,1),repmat(fs,L,1),idx,lag,lag/fs,idx>=first & idx<=last, ...
        'VariableNames',{'WindowSamples','FsHz','Index','LagSamples','LagSeconds','CandidateFit'});
    T = [T;part]; %#ok<AGROW>
end
end

function writeNotes(out,P,saved,expected)
f = fopen(fullfile(out,'METHODS.txt'),'w');
assert(f>=0,'Could not open window diagnostic notes.');
closer = onCleanup(@()fclose(f)); %#ok<NASGU>
fprintf(f,'Primary MDEA window diagnostics\n\n');
fprintf(f,'%d of %d recording entries supplied usable diagnostic tables.\n',saved,expected);
fprintf(f,'The primary geometry used %.4g s windows with %.4g%% overlap. Stripe width was %.4g, Rule %d.\n', ...
    P.WindowSeconds,100*P.Overlap,P.StripeWidth,P.Rule);
fprintf(f,['CHANNEL_WINDOWS contains one row per window and channel in a retained scalp ROI. ', ...
    'Each change in stripe index counts once, including jumps across multiple stripes. ', ...
    'The initial diffusion marker is excluded. Invalid inputs have missing counts. ', ...
    'WINDOW_SUMMARY pools channel-windows and includes Rest when available.\n\n']);
fprintf(f,['ST = %.4g and EN = %.4g index the lag vector of length L. MDEAcorrected uses ', ...
    'one-based entries round(ST*L) through round(EN*L), inclusive, within array bounds. ', ...
    'LAG_GRID lists all entries including repeats from flooring powers of 1.2. ', ...
    'Only finite entropy values at candidate lags enter the fit against log10(lag).\n\n'],P.ST,P.EN);
if P.IAAFTReplicates==0
    fprintf(f,'IAAFT was disabled. No surrogate spread estimates are available.\n');
    return
end
fprintf(f,['Each channel-window with finite observed delta has %d independent IAAFT starts. ', ...
    'The base seed is %u. StreamSeed identifies the stream for successive windows of a channel. ', ...
    'Each iteration imposes the Fourier magnitudes then restores the exact observed sample distribution ', ...
    'by rank. Iteration stops at relative magnitude error <= 0.01, a fixed point, or %d iterations. ', ...
    'The error is the Euclidean norm of the Fourier magnitude mismatch divided by the original ', ...
    'magnitude norm, with DC excluded. Results include above-tolerance runs and report their counts. ', ...
    'Compare the errors and convergence counts before interpreting the spread.\n\n'], ...
    P.IAAFTReplicates,P.IAAFTSeed,P.IAAFTMaxIterations);
fprintf(f,['SERIES_SPREAD compares temporal variability within a recording at channel and ROI levels. ', ...
    'Each ROI replicate averages the same channels as the observed ROI at that time. ', ...
    'Matched windows require the observation and every replicate to be finite. ', ...
    'WithinWindowIAAFTSD is the square root of the mean across windows of the sample variance over ', ...
    'replicates. TrajectoryIAAFTSD is the square root of the mean over replicates of the sample ', ...
    'variance across windows. The latter includes window-to-window shifts in the spectrum and amplitudes. ', ...
    'Each variance ratio divides the corresponding mean variance by the observed temporal variance ', ...
    'on matched windows. Ratios are undefined for constant observed trajectories. SPREAD_SUMMARY ', ...
    'reports medians over recording-channel or recording-ROI series with equal weight per series.\n\n']);
fprintf(f,['These are descriptive finite-window reference distributions. Independent randomization ', ...
    'breaks cross-channel dependence and the sample sharing of overlapping windows, so ROI values ', ...
    'are conditional on those assumptions. The variance ratios can exceed one. They cannot identify ', ...
    'the fraction of observed variation due solely to estimator noise. No window-level independence ', ...
    'or evidence of nonlinear dynamics is inferred.\n']);
end

%% Figures for the main paper

function music2_figures(files,results,C,Craw,Cplv,Cspec,P,OUT)
% Figures 1-7 in Music2 order, plus numerical tables for the comparison panel.
[montage,names,edges]=music2_regions();
F=fullfile(OUT,'FIGURES','MAIN');
if ~isfolder(F),mkdir(F);end
for sub={'VECTOR_PDF','JPG_600DPI'}
    if ~isfolder(fullfile(F,sub{1})),mkdir(fullfile(F,sub{1}));end
end
D=fullfile(OUT,'FULL_COHORT_ROBUSTNESS');
V=fullfile(OUT,'UNIFIED_PUBLICATION','STATISTICAL_VALIDATION');
g=[P.WindowSeconds P.Overlap];
select=@(t)t(t.WindowSeconds==g(1)&t.Overlap==g(2),:);
primary=select(C);
rng(P.ExampleSeed,'twister');
savePanel(music2_scalp_figure(montage,names),F,1,P.PaperDPI);
[f,observation]=methodFigure(files,P); savePanel(f,F,2,P.PaperDPI);
[f,example]=trajectoryFigure(results,g,names);savePanel(f,F,3,P.PaperDPI);
save(fullfile(F,'OBSERVED_EXAMPLES.mat'),'observation','example');
% Preserve the seeded selection and expose all values quoted for Figs. 2 and 3.
% Report the actual measurements even if a different dataset changes the examples.
E=table(P.ExampleSeed,string(observation.Channel),observation.StartSample, ...
    observation.Fs,observation.Info.NumEvents,observation.Delta,observation.Info.R2, ...
    numel(example.Time),example.CS,'VariableNames',{'Seed','Channel','StartSample', ...
    'Fs','StripeTransitions','Delta','FitR2','TrajectoryWindows','TemporalCentralCS'});
writetable(E,fullfile(F,'OBSERVED_EXAMPLES.csv'));
if numel(files)==108 && P.ExampleSeed==20261220 && ...
        ~(strcmpi(E.Channel,'CP1') && E.StripeTransitions==998 && ...
        round(E.Delta,3)==0.502 && round(E.FitR2,3)==0.999 && round(E.TemporalCentralCS,3)==0.163)
    warning('Music2:ExampleCheck', ...
        'The observed examples differ from Figures 2 or 3. Check input versions and file order.');
end
f=music2_network_figure(primary,g,edges);
scale=getappdata(f,'Music2NetworkScale');
savePanel(f,F,4,P.PaperDPI);
writetable(array2table(scale,'VariableNames',{'ColorCenter','HalfRange','MaxAbsoluteChange','NCells'}), ...
    fullfile(F,'FIG04_SCALE.csv'));
A=matrixOf(primary,edges,'MeanDeltaCS');
savePanel(edgeHeatmap(A,edges),F,5,P.PaperDPI);
[f,stats]=comparisonFigure(A,select(Craw),select(Cplv),Cspec,edges,P);
writetable(stats,fullfile(D,'EFFECT_PATTERN_CORRESPONDENCE.csv'));
savePanel(f,F,6,P.PaperDPI);
T=readtable(fullfile(V,'PRIMARY_6p4s_50pct_COMPLETE_PRIMARY_RESULTS.csv'),'TextType','string');
savePanel(music2_ci_figure(T),F,7,P.PaperDPI);
for ext={'.jpg','.pdf'}
    copyfile(fullfile(F,['Fig07' ext{1}]),fullfile(V,['PRIMARY_6p4s_50pct_SIX_TASK_INFERENCE' ext{1}]));
end
fid=fopen(fullfile(F,'FIGURE_NOTES.txt'),'w');
fprintf(fid,'%s\n', ...
    '1. Schematic scalp positions. Colored electrodes show nominal ROI membership.', ...
    '2. Observed window with genuine stripe transitions and the fitted subset of the lag grid.', ...
    '3. Temporal and Central ROI trajectories at window centers. The association uses paired finite windows.', ...
    '4. Numbers show mean signed CS(task) minus CS(Rest). Blue and orange are below and above the mean over finite edge-task cells. Width increases with absolute change. A dotted edge with NA indicates missing data.', ...
    '5. Heatmap of the same signed changes. Each edge uses paired musicians with both estimates available.', ...
    '6. Each bar is a descriptive Spearman correlation of mean task-minus-Rest changes over the same finite edge-task cells, up to 60. Cell means use available paired musicians for each metric. Cells are dependent. See EFFECT_PATTERN_CORRESPONDENCE.csv for counts and the three 8-30 Hz spectral controls.', ...
    '7. Every musician contributes one mean of the available paired edges. Pointwise 95% BCa intervals use 5,000 resamples. The six two-sided sign-flip p values use Holm correction. See CIMethod for any fallback.', ...
    '8. Matched feature comparisons and partial Spearman CS controlling for alpha and beta power in both regions. Blue bars show unadjusted changes and orange bars show adjusted changes. See FULL_COHORT_ROBUSTNESS/SLOW_COMPARATORS.');
fclose(fid);
end

function savePanel(f,F,k,dpi)
cleanup=onCleanup(@()close(f)); %#ok<NASGU>
drawnow
base=sprintf('Fig%02d',k);
exportgraphics(f,fullfile(F,'MAIN_FIGURES.pdf'),'ContentType','vector','Append',k>1);
exportgraphics(f,fullfile(F,[base '.pdf']),'ContentType','vector');
exportgraphics(f,fullfile(F,[base '.jpg']),'Resolution',dpi);
copyfile(fullfile(F,[base '.pdf']),fullfile(F,'VECTOR_PDF',[base '.pdf']));
copyfile(fullfile(F,[base '.jpg']),fullfile(F,'JPG_600DPI',[base '.jpg']));
end

function [f,observed]=methodFigure(files,P)
[montage,~]=music2_regions();
for k=randperm(numel(files))
    [x,fs,~,loc]=read_set_file(fullfile(files(k).folder,files(k).name));
    labs=string({loc.labels});
    ch=find(ismember(upper(labs),upper(string([montage{:}]))));
    nw=round(P.WindowSeconds*fs);step=round(nw*(1-P.Overlap));
    starts=1:step:size(x,2)-nw+1;
    for j=randperm(numel(ch))
        if isempty(starts),continue;end
        start=starts(randi(numel(starts)));
        w=double(x(ch(j),start:start+nw-1));
        if any(~isfinite(w))||std(w)==0,continue;end
        [d,q]=MDEAcorrected(w,P.StripeWidth,P.Rule,P.ST,P.EN,0);
        if ~isfinite(d),continue;end
        observed=struct('File',string(files(k).name),'Channel',labs(ch(j)),'StartSample',start, ...
            'Fs',fs,'Delta',d,'Info',q);
        f=figure('Visible','off','Color','w','Position',[60 60 1260 550]);
        t=tiledlayout(f,1,2,'TileSpacing','loose','Padding','loose');
        ax=nexttile(t);hold(ax,'on');
        time=(0:nw-1)/fs;
        for a=P.StripeWidth:P.StripeWidth:1
            yline(ax,a,':','Color',[.54 .56 .59],'LineWidth',1);
        end
        plot(ax,time,q.NormalizedData,'Color',[.08 .30 .47],'LineWidth',1);
        plot(ax,time(q.StartEvent),-.04*ones(size(q.StartEvent)),'|','Color',[.80 .28 .08]);
        xlim(ax,[0 time(end)]);ylim(ax,[-.09 1.05]);xlabel(ax,'Time within window (s)');
        ylabel(ax,'Normalized EEG amplitude');
        title(ax,sprintf('%s    |    %d stripe transitions',char(labs(ch(j))),q.NumEvents));
        ax=nexttile(t);hold(ax,'on');use=q.FitMask;
        plot(ax,q.LogLag,q.Entropy,'o','Color',[.25 .37 .45],'MarkerSize',6);
        plot(ax,q.LogLag(use),q.Entropy(use),'o','MarkerFaceColor',[.08 .30 .47],'Color',[.08 .30 .47]);
        plot(ax,q.LogLag(use),polyval(q.FitLine,q.LogLag(use)),'-','Color',[.80 .28 .08],'LineWidth',2);
        xlabel(ax,'log_{10}(lag in samples)');ylabel(ax,'Diffusion entropy (base 10)');
        title(ax,sprintf('\\delta = %.3f    |    R^2 = %.3f',d,q.R2));
        legend(ax,{'Entropy','Fitted points','Linear fit'},'Location','northwest');
        set(findall(f,'Type','axes'),'FontName','Arial','FontSize',14,'Box','off');
        return
    end
end
error('No valid observed MDEA example available.');
end

function [f,example]=trajectoryFigure(results,g,names)
for k=randperm(numel(results))
    for j=1:numel(results{k})
        a=results{k}{j};
        if isempty(a)||a.WindowSeconds~=g(1)||a.Overlap~=g(2)||~isfinite(a.CS(2)),continue;end
        t=((a.WindowSamples-1)/2+(0:a.NWindows-1)'*a.StepSamples)/a.Fs;
        example=struct('File',a.File,'Time',t,'Temporal',a.Delta(:,1),'Central',a.Delta(:,3),'CS',a.CS(2));
        f=figure('Visible','off','Color','w','Position',[90 90 1190 580]);
        ax=axes(f);plot(ax,t,a.Delta(:,[1 3]),'LineWidth',1.8);
        xlim(ax,[t(1) t(end)]);box(ax,'off');grid(ax,'on');
        set(ax,'FontName','Arial','FontSize',14,'LineWidth',1);
        xlabel(ax,'Window center (s)');ylabel(ax,'Scaling exponent  \delta(t)');
        legend(ax,names([1 3]),'Location','northoutside','Orientation','horizontal');
        title(ax,sprintf('T-C    |    Spearman CS = %.3f',a.CS(2)));
        return
    end
end
error('No valid Temporal-Central example at the primary geometry.');
end

function A=matrixOf(t,edges,col)
A=nan(10,6);
if isempty(t),return;end
[ok,i]=ismember(string(t.Edge),string(edges));
idx=sub2ind([10 6],i,t.Task);
assert(all(ok)&&numel(idx)==numel(unique(idx)),'Check edge and condition labels.');
A(idx)=t.(col);
end

function f=edgeHeatmap(A,edges)
f=figure('Visible','off','Color','w','Position',[60 60 1280 850]);
ax=axes(f,'Position',[.13 .20 .715 .70]);
limit=max(.30,max(abs(A(:)),[],'omitnan'));
heat(ax,A,edges,limit,16);
xticklabels(ax,{'Coordination','Call-and-response','Familiar','Unfamiliar','Improvisation','Listening'});
xtickangle(ax,22);ylabel(ax,'ROI pair');title(ax,'Mean signed CS change from Rest');
cb=colorbar(ax,'Position',[.88 .20 .018 .70]);cb.Label.String='Mean \DeltaCS';
for e=1:10
    for t=1:6
        v=A(e,t);s='NA';color=[.08 .12 .18];
        if isfinite(v)
            s=sprintf('%+.3f',v);
            if abs(v)>.64*limit,color=[1 1 1];end
        end
        text(ax,t,e,s,'FontName','Arial','FontSize',15,'Color',color,'FontWeight','bold', ...
            'HorizontalAlignment','center','VerticalAlignment','middle');
    end
end
end

function heat(ax,A,edges,lim,fs)
im=imagesc(ax,A,[-lim lim]);im.AlphaData=double(isfinite(A));
colormap(ax,interp1([0 .5 1],[.05 .25 .48;.985 .98 .96;.62 .19 .06],linspace(0,1,257)));
set(ax,'FontName','Arial','FontSize',fs,'TickLabelInterpreter','none','TickLength',[0 0], ...
    'XTick',1:6,'XTickLabel',{'Coord','C&R','Fam','Unfam','Imp','Listen'}, ...
    'YTick',1:10,'YTickLabel',edges,'Color',[.79 .80 .82]);
xtickangle(ax,28);
end

function [f,T]=comparisonFigure(A,raw,plv,spec,edges,P)
names=["Raw |r|";"Theta PLV";"Alpha PLV";"Beta PLV";"Coherence 8-30 Hz"; ...
    "Absolute imaginary coherency 8-30 Hz";"Debiased squared wPLI 8-30 Hz"];
M=nan(10,6,7);M(:,:,1)=matrixOf(raw,edges,'MeanDeltaAbsRawEEG');
metrics=["Coherence830","ImagCoherence830","DebiasedWPLI830"];
for k=1:3
    M(:,:,1+k)=matrixOf(plv(plv.Band==string(P.PLVBandNames{k}),:),edges,'MeanDeltaPLV');
    M(:,:,4+k)=matrixOf(spec(spec.Metric==metrics(k),:),edges,'MeanDelta');
end
values=nan(7,5);
for k=1:7
    B=M(:,:,k);use=isfinite(A)&isfinite(B);
    values(k,1)=nnz(use);
    if ~any(use(:)),continue;end
    values(k,2:4)=[mean(B(use)) min(B(use)) max(B(use))];
    if nnz(use)>=5 && std(A(use))>0 && std(B(use))>0
        values(k,5)=corr(A(use),B(use),'Type','Spearman');
    end
end
T=[table(names,'VariableNames',{'Metric'}),array2table(values,'VariableNames', ...
    {'NMatchedCells','MeanDeltaAcrossMatchedCells','MinimumDelta','MaximumDelta','SpearmanWithDeltaCS'})];
f=figure('Visible','off','Color','w','Position',[50 50 1660 1020]);
t=tiledlayout(f,2,3,'TileSpacing','loose','Padding','loose');
B=cat(3,A,M(:,:,1:4));limit=max(.30,max(abs(B(:)),[],'omitnan'));
head=["Signed CS";names(1:4)];
for k=1:5
    ax=nexttile(t);heat(ax,B(:,:,k),edges,limit,13);
    title(ax,head(k),'Interpreter','none');colorbar(ax);
end
ax=nexttile(t);hold(ax,'on');
bar(ax,1:4,values(1:4,5),'FaceColor',[.16 .39 .56],'EdgeColor','none');
yline(ax,0,'k:');ylim(ax,[-1.12 1.12]);xlim(ax,[.45 4.55]);
set(ax,'XTick',1:4,'XTickLabel',{'Raw |r|','Theta','Alpha','Beta'},'FontName','Arial','FontSize',13);
ylabel(ax,'Spearman \rho with \DeltaCS');
title(ax,{'Effect-pattern correspondence','Matched edge-task cells per bar'});
for k=1:4
    h=values(k,5);q=1;if h<0,q=-1;end
    if ~isfinite(h),h=0;end
    text(ax,k,h+q*.08,sprintf('n=%d',values(k,1)),'HorizontalAlignment','center','FontSize',11);
end
title(t,'Task minus Rest    |    6.4 s windows, 50% overlap','FontSize',17);
end

function f = music2_scalp_figure(montage,names)
% MUSIC2_SCALP_FIGURE  Figure 1. Nominal electrode assignment, viewed from above.
% Positions are schematic. Only electrodes assigned to the five ROIs are shown.
% Coordinates below determine spacing only. Membership comes from the analysis
% montage, including FC1-FC4 in Central and CP1-CP4 in Parietal.
names = string(names(:));
assert(isequal(names,["Temporal";"Frontal";"Central";"Parietal";"Occipital"]) ...
    && numel(montage)==5,'Expected the five Music2 regions in T/F/C/P/O order.');
codes = {'T','F','C','P','O'};

% Left-to-right order from the participant's perspective, nose at the top.
% Each cell contains labels, x and y for one scalp row in units of head radius.
xf = (-4:4)*.190;
yf = [.426 .450 .478 .495 .505 .495 .478 .450 .426];
xt = [-.855 -.398 -.151 .151 .398 .855];
yt = [.232 .243 .255 .255 .243 .232];
rows = {
    'AF7 AF3 AFz AF4 AF8',        [-.588 -.311 0 .311 .588], [.648 .714 .742 .714 .648]
    'F7 F5 F3 F1 Fz F2 F4 F6 F8', xf, yf
    'FT7 FC3 FC1 FC2 FC4 FT8',     xt, yt
    'T7 C5 C3 C1 Cz C2 C4 C6 T8', (-4:4)*.225, zeros(1,9)
    'TP7 CP3 CP1 CP2 CP4 TP8',     xt, -yt
    'P7 P5 P3 P1 Pz P2 P4 P6 P8', xf, -yf
    'PO7 PO3 PO4 PO8',             [-.588 -.334 .334 .588], [-.648 -.688 -.688 -.648]
    'O1 Oz O2',                    [-.226 0 .226], [-.862 -.892 -.862]
    };
labels = strings(0,1);
xy = zeros(0,2);
for j = 1:size(rows,1)
    newLabels = split(string(rows{j,1}));
    labels = [labels; newLabels(:)]; %#ok<AGROW>
    xy = [xy; rows{j,2}(:),rows{j,3}(:)]; %#ok<AGROW>
end
owner = zeros(size(labels));
n = zeros(1,5);
for g = 1:5
    members = string(montage{g}(:));
    [present,idx] = ismember(upper(members),upper(labels));
    assert(all(present) && numel(unique(idx))==numel(idx), ...
        'Missing or repeated electrode in the %s montage.',char(names(g)));
    assert(all(owner(idx)==0),'An electrode belongs to multiple ROIs.');
    owner(idx) = g;
    n(g) = numel(idx);
end
assert(all(owner>0) && isequal(n,[6 14 11 13 7]),'Inconsistent Music2 electrode counts.');
radius = .084;
dist = hypot(xy(:,1)-xy(:,1)',xy(:,2)-xy(:,2)');
assert(min(dist(triu(true(size(dist)),1)))>2*radius && ...
    all(hypot(xy(:,1),xy(:,2))+radius<1),'Check electrode spacing.');

% Scale both typography and geometry in points for consistent vector output.
ppu = 300;
xl = [-1.15 1.15]; yl = [-1.62 1.24];
f = figure('Visible','off','Color','w','Units','points','MenuBar','none', ...
    'ToolBar','none','Position',[20 20 ppu*diff(xl) ppu*diff(yl)], ...
    'Name','Figure 1 - EEG scalp regions','NumberTitle','off','Renderer','painters');
ax = axes('Parent',f,'Units','normalized','Position',[0 0 1 1], ...
    'XLim',xl,'YLim',yl,'DataAspectRatio',[1 1 1],'Visible','off');
hold(ax,'on');
ink = [30 43 56]/255;
outline = [77 92 108]/255;
colors = [179 59 67; 36 102 161; 22 121 86; 171 108 9; 128 70 147]/255;
theta = linspace(0,2*pi,129);
% Head, nose and ears. The electrodes use individual colored disks so that
% shaded areas do not imply measured anatomical or source boundaries.
plot(ax,cos(theta),sin(theta),'Color',outline,'LineWidth',2.3);
plot(ax,[-.102 0 .102],[.995 1.116 .995],'Color',outline,'LineWidth',2.3);
t = linspace(-pi/2,pi/2,65);
for s = [-1 1]
    plot(ax,s*(.986+.089*cos(t)),.166*sin(t),'Color',outline,'LineWidth',2.3);
end
labelAt(ax,0,1.180,'Anterior',17,ink,'normal');
labelAt(ax,0,-1.068,'Posterior',17,ink,'normal');
labelAt(ax,-.765,1.081,'Schematic top view',16,outline,'normal');

% Fit all channel names to the same type size, including the longest labels.
h = gobjects(numel(labels),1);
for j = 1:numel(labels)
    x = xy(j,1); y = xy(j,2); col = colors(owner(j),:);
    patch(ax,x+radius*cos(theta),y+radius*sin(theta),.84+.16*col, ...
        'EdgeColor',col,'LineWidth',1.8);
    h(j) = labelAt(ax,x,y,char(labels(j)),18,ink,'bold');
end
drawnow;
ext = cell2mat(get(h,'Extent'));
span = max(hypot(ext(:,3),ext(:,4)));
if span>1.90*radius
    set(h,'FontSize',18*(1.90*radius/span));
end

% Two centered rows preserve the T/F/C/P/O order and keep the key separate.
plot(ax,[-1.055 1.055],[-1.165 -1.165],'Color',[.77 .81 .85],'LineWidth',1.2);
xc = [-.72 0 .72 -.36 .36];
yc = [-1.296 -1.296 -1.296 -1.495 -1.495];
for g = 1:5
    x = xc(g)-.218; y = yc(g);
    patch(ax,x+.069*cos(theta),y+.069*sin(theta),colors(g,:), ...
        'EdgeColor','none');
    labelAt(ax,x,y,codes{g},19,[1 1 1],'bold');
    label = sprintf('%s (%d)',char(names(g)),n(g));
    key = labelAt(ax,x+.097,y,label,19,ink,'normal');
    set(key,'HorizontalAlignment','left');
end
drawnow;
end

function h = labelAt(ax,x,y,txt,fs,col,weight)
h = text(ax,x,y,txt,'Units','data','Interpreter','none', ...
    'HorizontalAlignment','center','VerticalAlignment','middle', ...
    'FontName','Arial','FontUnits','points','FontSize',fs,'FontWeight',weight, ...
    'Color',col,'Clipping','on');
end

function f = music2_network_figure(C,g,edgeNames,task,stripes)
%MUSIC2_NETWORK_FIGURE  Six descriptive signed CS networks at one geometry.
% C contains edge-by-task paired means. Supply task and stripes together for
% a supplementary comparison of stripe widths at one task and geometry.
% The primary color center weights each finite edge-by-task mean equally.
% Neither network-wide inference nor edgewise q values enter the drawing.
conditions = {'Coordination','Call-and-response','Familiar','Unfamiliar', ...
    'Improvisation','Listening'};
names = {'T','F','C','P','O'};
edges = string(edgeNames(:));
assert(numel(edges)==10,'Expected ten unique edges across T, F, C, P and O.');
pairs = zeros(10,2);
for j = 1:10
    parts = split(edges(j),'-');
    [ok,idx] = ismember(parts,string(names));
    assert(numel(idx)==2 && all(ok) && idx(1)~=idx(2), ...
        'Unknown or invalid edge %s. Use the T/F/C/P/O codes.',char(edges(j)));
    pairs(j,:) = idx(:)';
end
assert(size(unique(sort(pairs,2),'rows'),1)==10,'Duplicate undirected edge.');
Z = C(abs(C.WindowSeconds-g(1))<1e-9 & abs(C.Overlap-g(2))<1e-12 ...
    & ismember(C.Task,1:6),:);
isStripe = nargin==5;
if isStripe
    assert(isscalar(task) && ismember(task,1:6) && ~isempty(stripes), ...
        'Provide one task and at least one stripe width.');
    stripes = stripes(:)';
    keep = false(height(Z),1);
    for s = stripes
        keep = keep | abs(Z.StripeWidth-s)<1e-12;
    end
    Z = Z(keep,:);
    nPanel = numel(stripes);
    nCol = min(3,nPanel);
    heading = sprintf('%s - Rest    |    %.1f s windows, %.0f%% overlap', ...
        conditions{task},g(1),100*g(2));
else
    assert(nargin==3,'Specify both the task and the stripe widths, or neither.');
    nPanel = 6;
    nCol = 2;
    heading = sprintf('Signed CS changes from Rest     |     %.1f s windows, %.0f%% overlap',g(1),100*g(2));
end
Z.Edge = string(Z.Edge);
assert(all(ismember(Z.Edge,edges)),'Unexpected regional label in signed CS contrasts.');
% Use all six conditions for the scale, including on the separate stripe pages.
v = Z.MeanDeltaCS(isfinite(Z.MeanDeltaCS));
if isempty(v)
    center = NaN; span = 0; maxAbs = 0;
else
    center = mean(v);
    span = max(abs(v-center));
    maxAbs = max(abs(v));
end
% Keep all artwork in one normalized axes. Fixed positions in physical
% units can place the top row beyond the actual MATLAB figure viewport.
% W and H describe the reference layout, not a requested monitor size.
nRow = ceil(nPanel/nCol);
W = 20+371*max(2,nCol);
H = 172+300*nRow;
dpi = get(groot,'ScreenPixelsPerInch');
if ~isfinite(dpi) || dpi<=0, dpi=96; end
screen = get(groot,'ScreenSize');
if ~strcmpi(get(groot,'Units'),'pixels') || any(screen(3:4)<200)
    screen = [1 1 1024 768];
end
scale = min([dpi/72, .94*screen(3)/W, .88*screen(4)/H]);
sz = max(1,floor([W H]*scale));
origin = screen(1:2)+floor((screen(3:4)-sz)/2);
f = figure('Visible','off','WindowStyle','normal','MenuBar','none', ...
    'ToolBar','none','Units','pixels','Position',[origin sz], ...
    'Color','w','InvertHardcopy','off','NumberTitle','off', ...
    'PaperPositionMode','auto');
setappdata(f,'KM_PublicationNetworkFigure',true);
setappdata(f,'Music2NetworkScale',[center span maxAbs numel(v)]);
ax = axes('Parent',f,'Units','normalized','Position',[.01 .01 .98 .98], ...
    'XLim',[0 W],'YLim',[0 H],'YDir','normal','NextPlot','add', ...
    'Visible','off','Clipping','off','SortMethod','childorder', ...
    'Tag','Music2NetworkCanvas');
drawnow
% Fit point-sized typography and markers to the actual drawable area.
viewport = getpixelposition(ax);
s = min(viewport(3:4)./[W H])*72/dpi;
assert(isfinite(s) && s>0,'Invalid Music2 figure viewport.');
setappdata(f,'Music2NetworkLayout',[W H s]);
ink = [.094 .149 .216]; muted = [.251 .329 .416];
% Anchor all four page edges when exportgraphics crops to the content.
patch(ax,[0 W W 0],[0 0 H H],'w','EdgeColor','none','Clipping','off', ...
    'Tag','Music2PageBoundary');
networkLabel(ax,W/2,H-24,heading,18*s,'Music2NetworkHeading',ink);
markers = zeros(5*nPanel,2);
for i = 1:nPanel
    row = floor((i-1)/nCol);
    col = mod(i-1,nCol);
    x0 = W/2+(col-(nCol-1)/2)*371;
    y0 = H-334-row*300;
    if isStripe
        A = Z(Z.Task==task & abs(Z.StripeWidth-stripes(i))<1e-12,:);
        ttl = sprintf('Stripe width %.3g',stripes(i));
    else
        A = Z(Z.Task==i,:);
        ttl = [conditions{i} ' ' char(8722) ' Rest'];
    end
    assert(numel(unique(A.Edge))==height(A),'Multiple means for one plotted edge.');
    values = nan(10,1);
    [have,j] = ismember(edges,A.Edge);
    values(have) = A.MeanDeltaCS(j(have));
    markers((i-1)*5+(1:5),:) = networkPanel(ax,x0,y0,ttl,names,pairs, ...
        values,center,span,maxAbs,s,ink);
end
bars = zeros(0,4);
if ~isempty(v)
    if span>eps(max(1,maxAbs))
        for z = -1:1
            x = W/2+175*z;
            line(ax,[x-54 x-10],[115 115],'Color',edgeColor(z), ...
                'LineWidth',4.5*s,'Clipping','off','Tag','Music2ScaleBar');
            bars(end+1,:)=[x-55 112 x-9 118]; %#ok<AGROW>
            networkLabel(ax,x+21,115,sprintf('%+.3f',center+z*span), ...
                13*s,'Music2NetworkKey',ink);
        end
    else
        networkLabel(ax,W/2,115,sprintf('Mean change %+.3f',center), ...
            13*s,'Music2NetworkKey',ink);
    end
    if isStripe
        label = sprintf('Color centers on the mean across tasks, edges and widths (%+.3f). Width shows absolute change.',center);
    else
        label = sprintf('Color shows position relative to the mean of all %d changes (%+.3f). Width shows absolute change.',numel(v),center);
    end
else
    label = 'No finite edge estimates at this geometry.';
end
note = networkLabel(ax,W/2,88,label,12.4*s,'Music2NetworkKey',muted);
note.FontWeight = 'normal';
networkLabel(ax,W/2,62,'T   Temporal        F   Frontal        C   Central        P   Parietal        O   Occipital', ...
    13*s,'Music2NetworkKey',ink);
detail = 'Numbers are mean signed changes. Dotted lines with NA indicate unavailable estimates.';
shown = Z;
if isStripe, shown = Z(Z.Task==task,:); end
if ismember('NMatched',shown.Properties.VariableNames) && ~isempty(shown)
    temporal = startsWith(shown.Edge,"T-") | endsWith(shown.Edge,"-T");
    a = networkCountRange(shown.NMatched(temporal));
    b = networkCountRange(shown.NMatched(~temporal));
    if ~isempty(a) && ~isempty(b)
        if isStripe
            detail = sprintf('Paired musicians per edge across stripe widths     T edges  %s       Other edges  %s',a,b);
        else
            detail = sprintf('Edges involving T include %s musicians per task. All other edges include %s.',a,b);
        end
    end
end
note = networkLabel(ax,W/2,33,detail,12.3*s,'Music2NetworkKey',muted);
note.FontWeight = 'normal';
% Include the title, swatches, legend, and all panels in the same check.
% Actual text extents account for any font substitution on this computer.
labels = findall(ax,'Type','text');
labels = labels(startsWith(string(get(labels,'Tag')),'Music2'));
assert(nnz(strcmp(get(labels,'Tag'),'Music2EdgeLabel'))==10*nPanel, ...
    'One or more network labels are missing.');
for attempt = 0:6
    drawnow
    if networkSeparated(labels,markers,bars,W,H), return; end
    if attempt<6
        for k = 1:numel(labels)
            labels(k).FontSize = .94*labels(k).FontSize;
        end
    end
end
close(f);
error('Music2:NetworkLayout','Could not fit the network labels in the available figure viewport.');
end

function str = networkCountRange(x)
x = x(isfinite(x));
if isempty(x)
    str = '';
elseif min(x)==max(x)
    str = sprintf('%d',min(x));
else
    str = sprintf('%d%s%d',min(x),char(8211),max(x));
end
end

function xy = networkPanel(ax,x0,y0,ttl,names,pairs,values,center,span,maxAbs,s,ink)
xy = [0 226;-140 143;-85 30;85 30;140 143]+[x0 y0];
lab = [0 248;-161 143;-85 10;85 10;161 143]+[x0 y0];
networkLabel(ax,x0,y0+278,ttl,16*s,'Music2PanelHeading',ink);
for e = 1:10
    p = xy(pairs(e,:),:);
    d = values(e);
    if isfinite(d)
        color = edgeColor((d-center)/max(span,eps(max(1,maxAbs))));
        width = 1.1+4.5*abs(d)/max(maxAbs,eps);
        style = '-';
    else
        color = [.70 .72 .75]; width = 1; style = ':';
    end
    line(ax,p(:,1),p(:,2),'Color',color,'LineWidth',width*s, ...
        'LineStyle',style,'Clipping','off','Tag','Music2NetworkEdge');
end
% Draw all lines before placing the white backing of each signed number.
for e = 1:10
    p = mean(xy(pairs(e,:),:),1);
    str = 'NA';
    if isfinite(values(e)), str = sprintf('%+.2f',values(e)); end
    h = networkLabel(ax,p(1),p(2),str,13*s,'Music2EdgeLabel',ink);
    set(h,'BackgroundColor','w','Margin',s);
end
for k = 1:5
    line(ax,xy(k,1),xy(k,2),'LineStyle','none','Marker','o','MarkerSize',13.8*s, ...
        'Color',ink,'MarkerFaceColor',ink,'MarkerEdgeColor','w','LineWidth',.9*s, ...
        'Clipping','off','Tag','Music2NetworkNode');
    networkLabel(ax,lab(k,1),lab(k,2),names{k},16*s,'Music2NodeLabel',ink);
end
end

function ok = networkSeparated(labels,xy,bars,W,H)
% Text objects use data units. Every bounding box therefore shares the
% reference layout coordinates regardless of screen size or resolution.
e = get(labels,'Extent');
extent = vertcat(e{:});
bounds = [extent(:,1:2)-1.5 extent(:,1:2)+extent(:,3:4)+1.5];
bounds = [bounds;xy-8 xy+8;bars];
ok = all(isfinite(bounds(:))) && all(bounds(:,1)>0 & bounds(:,2)>0 & ...
    bounds(:,3)<W & bounds(:,4)<H);
if ~ok, return; end
for k = 1:size(bounds,1)-1
    a = bounds(k,:); b = bounds(k+1:end,:);
    if any(a(1)<b(:,3) & b(:,1)<a(3) & a(2)<b(:,4) & b(:,2)<a(4))
        ok = false;
        return
    end
end
end

function h = networkLabel(ax,x,y,str,fs,tag,color)
h = text(ax,x,y,str,'Units','data','FontName','Arial','FontUnits','points', ...
    'FontSize',fs,'FontWeight','bold','Interpreter','none','Clipping','off', ...
    'HorizontalAlignment','center','VerticalAlignment','middle', ...
    'Color',color,'Tag',tag);
end

function c = edgeColor(z)
% Linear blue / slate / orange scale, centered on the unweighted cell mean.
base = [.52 .55 .59];
if z<0, endpoint = [.01 .27 .61]; else, endpoint = [.83 .23 .035]; end
c = base+min(1,abs(z))*(endpoint-base);
end

function f=music2_ci_figure(T)
% Reserve a separate annotation column. Width of the data range never
% controls the distance between an interval and its p value.
f=figure('Visible','off','Color','w','Position',[100 100 1220 620]);
ax=axes(f,'Position',[.23 .17 .54 .70]);hold(ax,'on');
info=axes(f,'Position',[.795 .17 .18 .70],'Visible','off');hold(info,'on');
bounds=[0;T.CI_Low;T.CI_High;T.MeanDeltaCS];bounds=bounds(isfinite(bounds));
pad=.07*max(.05,max(bounds)-min(bounds));
xlim(ax,[min(bounds)-pad max(bounds)+pad]);
xlim(info,[0 1]);n=height(T);
set([ax info],'YLim',[.35 n+.65],'YDir','reverse','FontName','Arial','FontSize',15);
xline(ax,0,':','Color',[.4 .45 .5],'LineWidth',1.5);
for i=1:n
    plot(ax,[T.CI_Low(i) T.CI_High(i)],[i i],'-','LineWidth',2.2,'Color',[.12 .26 .40]);
    plot(ax,T.MeanDeltaCS(i),i,'o','MarkerSize',9,'Color',[.12 .26 .40],'MarkerFaceColor',[.12 .26 .40]);
    s='NA';if isfinite(T.HolmFWERP(i)),s=sprintf('%.4f',T.HolmFWERP(i));end
    text(info,.13,i,sprintf('%d',T.NPeople(i)),'HorizontalAlignment','center','FontSize',14);
    text(info,.68,i,s,'HorizontalAlignment','center','FontSize',14);
end
text(info,.13,.05,'n','HorizontalAlignment','center','FontSize',15,'FontWeight','bold');
text(info,.68,.05,'Holm p','HorizontalAlignment','center','FontSize',15,'FontWeight','bold');
set(ax,'YTick',1:n,'YTickLabel',cellstr(string(T.TaskLabel)),'TickLabelInterpreter','none','TickDir','out','Box','off');
xlabel(ax,'Mean signed \DeltaCS with pointwise 95% musician bootstrap intervals');
title(ax,'Task minus Rest    |    6.4 s windows, 50% overlap','FontSize',16);
end

%% Supplementary analyses and figures

function music2_stripes(files,P,OUT,progress)
% Nine matched geometries for all three stripe widths.
D=fullfile(OUT,'STRIPE_SIZE_SENSITIVITY');if ~isfolder(D),mkdir(D);end
assert(abs(P.StripeSweepWindowSeconds-P.WindowSeconds)<1e-12 && ...
    abs(P.StripeSweepOverlap-P.Overlap)<1e-12, ...
    'Matched stripe geometry must equal the main primary geometry.');
stripes=P.StripeSweep(:)'; assert(any(abs(stripes-P.StripeWidth)<1e-12), ...
    'Primary stripe must occur in sensitivity grid.');
assert(all(stripes>0 & stripes<1) && numel(unique(stripes))==numel(stripes), ...
    'Stripe grid must contain distinct values between zero and one.');
allC=table();allQ=table();allR=table();
for k=1:numel(stripes)
    sw=stripes(k);
    if abs(sw-P.StripeWidth)<1e-12
        source=fullfile(OUT,'FULL_COHORT_ROBUSTNESS');
        fprintf('STRIPE %g: reusing main cohort results.\n',sw);
    else
        source=fullfile(D,sprintf('STRIPE_%03d',round(sw*1000)));
        if ~isfolder(source),mkdir(source);end
        P2=P;P2.StripeWidth=sw;P2.SweepWindowSeconds=P.SweepWindowSeconds;
        P2.SweepOverlaps=P.SweepOverlaps;P2.GeneratePaperFigures=false;
        P2.RunPLVComparison=false; % PLV is invariant to MDEA stripe width; do not recompute it in stripe-only subruns.
        % The subrun uses the exact same full-cohort estimator/statistical code.
        P2.RunSpectralComparators=false;
        music2_cohort(files,P2,source,progress);
        source=fullfile(source,'FULL_COHORT_ROBUSTNESS');
    end
    C=readtable(fullfile(source,'SIGNED_CS_MATCHED_TASK_VS_REST_BY_GEOMETRY.csv'));
    Q=readtable(fullfile(source,'ALL_GROUP_QC.csv'));
    R=readtable(fullfile(source,'ALL_EDGES_ALL_GEOMETRIES.csv'));
    % readtable can import text columns as cell arrays, categorical arrays, or
    % strings depending on MATLAB release / CSV contents. Normalize here so
    % all downstream comparisons are type-safe and reproducible.
    if ismember('Edge',C.Properties.VariableNames), C.Edge=string(C.Edge); end
    if ismember('Edge',R.Properties.VariableNames), R.Edge=string(R.Edge); end
    nConfiguredEdges=nchoosek(5,2);
    nTaskContrasts=numel(unique(C.Task));
    expectedContrasts=nConfiguredEdges*nTaskContrasts*numel(P.SweepWindowSeconds)*numel(P.SweepOverlaps);
    assert(height(C)==expectedContrasts, ...
        'Expected %d edge x task x geometry contrasts per stripe for the 5-node network, but found %d.', ...
        expectedContrasts,height(C));
    C.StripeWidth=repmat(sw,height(C),1);
    Q.StripeWidth=repmat(sw,height(Q),1);
    R.StripeWidth=repmat(sw,height(R),1);
    allC=[allC;C];allQ=[allQ;Q];allR=[allR;R]; %#ok<AGROW>
end
writetable(allC,fullfile(D,'STRIPE_MATCHED_TASK_VS_REST.csv'));
writetable(allQ,fullfile(D,'STRIPE_GROUP_FIT_QC.csv'));
writetable(allR,fullfile(D,'STRIPE_ALL_EDGES.csv'));

% -------- STRIPE-CHOICE DIAGNOSTICS (independent of task significance) --------
% Summarize estimator quality across files/tasks/groups. These quantities are
% used to judge whether larger stripes become too coarse/sparse.
Diag=table();
for k=1:numel(stripes)
 sw=stripes(k);
 z=allQ(abs(allQ.StripeWidth-sw)<1e-12,:);
 if isempty(z),continue;end
 medR2=median(z.MeanFitR2,'omitnan');
 q25R2=prctile(z.MeanFitR2(isfinite(z.MeanFitR2)),25);
 q75R2=prctile(z.MeanFitR2(isfinite(z.MeanFitR2)),75);
 meanFinite=mean(z.FiniteFraction,'omitnan');
 medEvents=median(z.MeanEventsPerWindow,'omitnan');
 medEventFrac=median(z.EventFraction,'omitnan');
 medDeltaSD=median(z.DeltaSD,'omitnan');
 fracR2_090=mean(z.MeanFitR2(isfinite(z.MeanFitR2))>=.90);
 fracFinite_090=mean(z.FiniteFraction(isfinite(z.FiniteFraction))>=.90);
 row=table(sw,height(z),medR2,q25R2,q75R2,meanFinite,medEvents,medEventFrac, ...
     medDeltaSD,fracR2_090,fracFinite_090, ...
     'VariableNames',{'StripeWidth','NGroupRecords','MedianFitR2','FitR2_Q25','FitR2_Q75', ...
     'MeanFiniteFraction','MedianEventsPerWindow','MedianEventFraction','MedianDeltaSD', ...
     'FractionFitR2_GE_090','FractionFinite_GE_090'});
 Diag=[Diag;row]; %#ok<AGROW>
end
% Express event retention and delta variability relative to the central/primary 0.18.
ip=find(abs(Diag.StripeWidth-P.StripeWidth)<1e-12,1);
if ~isempty(ip)
 Diag.EventsRelativeToPrimary=Diag.MedianEventsPerWindow./Diag.MedianEventsPerWindow(ip);
 Diag.EventFractionRelativeToPrimary=Diag.MedianEventFraction./Diag.MedianEventFraction(ip);
 Diag.DeltaSDRelativeToPrimary=Diag.MedianDeltaSD./Diag.MedianDeltaSD(ip);
else
 Diag.EventsRelativeToPrimary=nan(height(Diag),1);
 Diag.EventFractionRelativeToPrimary=nan(height(Diag),1);
 Diag.DeltaSDRelativeToPrimary=nan(height(Diag),1);
end
writetable(Diag,fullfile(D,'STRIPE_CHOICE_DIAGNOSTICS.csv'));

save(fullfile(D,'STRIPE_SWEEP.mat'),'allC','allQ','allR','Diag','P','-v7.3');
progress.beginStage('Matched stripe sensitivity',1,2);
% Numerical QC for stripe choice: deliberately independent of task p-values.
f=figure('Visible','off','Color','w','Position',[40 40 1600 900]);
tl=tiledlayout(f,2,3,'Padding','compact','TileSpacing','compact');

nexttile(tl);
plot(Diag.StripeWidth,Diag.MedianFitR2,'-o','LineWidth',1.5); hold on;
plot(Diag.StripeWidth,Diag.FitR2_Q25,'--','LineWidth',1);
plot(Diag.StripeWidth,Diag.FitR2_Q75,'--','LineWidth',1);
xline(P.StripeWidth,':',sprintf('Primary %.2f',P.StripeWidth),'LabelVerticalAlignment','bottom');
xlabel('Stripe width');ylabel('MDEA fit R^2');grid on;
title('Fit quality (median and IQR)');

nexttile(tl);
plot(Diag.StripeWidth,Diag.MeanFiniteFraction,'-o','LineWidth',1.5); hold on;
xline(P.StripeWidth,':',sprintf('Primary %.2f',P.StripeWidth),'LabelVerticalAlignment','bottom');
xlabel('Stripe width');ylabel('Finite delta fraction');ylim([0 1.02]);grid on;
title('Estimator success rate');

nexttile(tl);
plot(Diag.StripeWidth,Diag.MedianEventsPerWindow,'-o','LineWidth',1.5); hold on;
xline(P.StripeWidth,':',sprintf('Primary %.2f',P.StripeWidth),'LabelVerticalAlignment','bottom');
xlabel('Stripe width');ylabel('Median events / window');grid on;
title('Stripe-transition event count');

nexttile(tl);
plot(Diag.StripeWidth,Diag.MedianEventFraction,'-o','LineWidth',1.5); hold on;
xline(P.StripeWidth,':',sprintf('Primary %.2f',P.StripeWidth),'LabelVerticalAlignment','bottom');
xlabel('Stripe width');ylabel('Median events / sample');grid on;
title('Event density');

nexttile(tl);
plot(Diag.StripeWidth,Diag.EventsRelativeToPrimary,'-o','LineWidth',1.5); hold on;
yline(1,':'); xline(P.StripeWidth,':',sprintf('Primary %.2f',P.StripeWidth),'LabelVerticalAlignment','bottom');
xlabel('Stripe width');ylabel(sprintf('Events relative to SZ=%.2f',P.StripeWidth));grid on;
title('Event retention vs primary');

nexttile(tl);
plot(Diag.StripeWidth,Diag.DeltaSDRelativeToPrimary,'-o','LineWidth',1.5); hold on;
yline(1,':'); xline(P.StripeWidth,':',sprintf('Primary %.2f',P.StripeWidth),'LabelVerticalAlignment','bottom');
xlabel('Stripe width');ylabel(sprintf('delta SD relative to SZ=%.2f',P.StripeWidth));grid on;
title('Scaling-trajectory variability');


title(tl,'Stripe-width diagnostics');
exportgraphics(f,fullfile(D,'STRIPE_SENSITIVITY_DIAGNOSTICS.pdf'),'ContentType','vector');
close(f);
progress.update(1);
unified_matched_stripe_figures(OUT,P);
progress.update(2);
end

function unified_matched_stripe_figures(OUT,P)
% The same nine-geometry MDEA/CS pipeline generated all stripe results.
D=fullfile(OUT,'STRIPE_SIZE_SENSITIVITY');
T=readtable(fullfile(D,'STRIPE_MATCHED_TASK_VS_REST.csv'));
B=readtable(fullfile(OUT,'FULL_COHORT_ROBUSTNESS','SIGNED_CS_MATCHED_TASK_VS_REST_BY_GEOMETRY.csv'));
assert(all(ismember({'StripeWidth','MeanDeltaCS','WindowSeconds','Overlap','Task','Edge'},T.Properties.VariableNames)), ...
    'Matched sweep missing required columns');
C=T(abs(T.StripeWidth-P.StripeWidth)<1e-10,:);
assert(height(C)==height(B),'Central-stripe row count differs from primary analysis');
keys={'WindowSeconds','Overlap','Task','Edge'};
C.Edge=string(C.Edge);B.Edge=string(B.Edge);
C=sortrows(C,keys);B=sortrows(B,keys);
assert(isequal(C(:,keys),B(:,keys)) && isequal(isfinite(C.MeanDeltaCS),isfinite(B.MeanDeltaCS)), ...
    'Central-stripe keys or missing values disagree.');
err=max(abs(C.MeanDeltaCS-B.MeanDeltaCS),[],'omitnan');
assert(isfinite(err)&&err<1e-10,'Primary 0.18 and supplementary 0.18 do not match! Max discrepancy: %.6g',err);
W=unique(T.StripeWidth); W=sort(W);
G=unique(T.WindowSeconds); O=unique(T.Overlap);
assert(numel(G)==3&&numel(O)==3,'Matched sensitivity did not include all nine geometries');
F=fullfile(OUT,'UNIFIED_VALIDATION');if ~isfolder(F),mkdir(F);end
m=nan(numel(W),1); med=nan(numel(W),1);lo=nan(numel(W),1);hi=nan(numel(W),1);n=zeros(numel(W),1);
for k=1:numel(W)
 z=T(abs(T.StripeWidth-W(k))<1e-10,:); v=z.MeanDeltaCS(isfinite(z.MeanDeltaCS));
 n(k)=numel(v);if isempty(v),continue;end
 m(k)=mean(v);med(k)=median(v);lo(k)=min(v);hi(k)=max(v);
end
Summary=table(W,m,med,lo,hi,n,'VariableNames',{'StripeWidth','MeanOfGeometryEdgeTaskMeans','MedianOfGeometryEdgeTaskMeans','MinContrast','MaxContrast','NContrasts'});
writetable(Summary,fullfile(F,'MATCHED_STRIPE_SUMMARY.csv'));
check=table(P.StripeWidth,height(B),height(C),err,numel(G)*numel(O), ...
 'VariableNames',{'ReferenceStripe','NPrimaryContrasts','NMatchedContrasts','MaxAbsoluteDifference','NGeometries'});
writetable(check,fullfile(F,'PRIMARY_SUPPLEMENT_EXACT_MATCH.csv'));
fig=figure('Visible','off','Color','w','Units','pixels','Position',[100 100 2200 1250]);
tl=tiledlayout(fig,2,1,'TileSpacing','compact','Padding','compact');
ax=nexttile(tl);plot(ax,W,m,'-o','LineWidth',2,'MarkerSize',8);hold(ax,'on');
xline(ax,P.StripeWidth,'--','Primary 0.18','LineWidth',1.2,'HandleVisibility','off');
yline(ax,0,':','LineWidth',1,'HandleVisibility','off');grid(ax,'on');
ylabel(ax,'Mean signed \DeltaCS');xlabel(ax,'Stripe width');
title(ax,'Matched nine-geometry signed CS sensitivity (same estimand and analysis)');
ax=nexttile(tl);hold(ax,'on');
geometryHandles=gobjects(numel(G)*numel(O),1); geometryIndex=0;
for gi=1:numel(G)
 for oi=1:numel(O)
  z=nan(size(W));for k=1:numel(W)
   ix=abs(T.StripeWidth-W(k))<1e-10 & T.WindowSeconds==G(gi) & abs(T.Overlap-O(oi))<1e-10;
   z(k)=mean(T.MeanDeltaCS(ix),'omitnan');
  end
  geometryIndex=geometryIndex+1;
  geometryHandles(geometryIndex)=plot(ax,W,z,'-o','LineWidth',1.6,'MarkerSize',5,'DisplayName',sprintf('%.1fs / %g%%',G(gi),O(oi)*100));
 end
end
xline(ax,P.StripeWidth,'--','LineWidth',1.2,'HandleVisibility','off');
yline(ax,0,':','HandleVisibility','off');grid(ax,'on');
xlabel(ax,'Stripe width');ylabel(ax,'Mean signed \DeltaCS');
title(ax,'Geometry-specific sensitivity; geometries are not independent subjects');
legend(ax,geometryHandles(1:geometryIndex),'Location','eastoutside','FontSize',15,'AutoUpdate','off');
set(findall(fig,'Type','axes'),'FontName','Arial','FontSize',11,'LineWidth',1);
name=fullfile(F,'S04_MATCHED_STRIPE_CS');
exportgraphics(fig,[name '.jpg'],'Resolution',600);
exportgraphics(fig,[name '.pdf'],'ContentType','vector');
savefig(fig,[name '.fig']);close(fig);
fid=fopen(fullfile(F,'READ_ME_FIRST.txt'),'w');
fprintf(fid,['MATCHED STRIPE SENSITIVITY\n', ...
 'Central stripe rows were reused. The 540-row check verifies internal consistency only.\n', ...
 'Means plotted across 540 edge-task-geometry contrasts; these are NOT independent subjects or inferential confidence intervals.\n', ...
 'The original 16-window V15/V16 supplementary CS figure is replaced by this matched figure for publication.\n', ...
 'Other V15 diagnostics (MDEA, survival, renewal) remain separate.\n', ...
 'Do not claim significance/robustness from a descriptive curve alone.\n']);fclose(fid);
end

function music2_supplement(OUT,files,common,progress)
% Separate estimator, survival and renewal diagnostics from the same recordings.
rng(7,'twister');
P=struct;
P.Stripes=[.13:.01:.23 .25 .27]; % measured fine-resolution stripe sweep, includes .15
P.WindowSamples=10000; P.MaxWindows=24; P.MinCSWindows=8;
% More temporal samples in the candidate region; same windows within each width.
P.FocusStripes=P.Stripes; P.FocusMaxWindows=P.MaxWindows; % identical temporal windows
% A single temporal channel is allowed but flagged as reduced spatial robustness.
P.MinTemporalChannels=1; P.MinCentralChannels=2;
P.RequireMultiChannelConfirmation=true;
P.Rule=1; P.ST=.20; P.EN=.80;
P.MuMin=1;P.MuMax=4;P.MuR2Min=.90; % fitted span is descriptive, never an acceptance gate
P.MuFitMode="manual";P.MuTauStart=2;P.MuTauEnd=20; % FIXED for every survival fit; never optimized per panel
P.MinFitPoints=8;P.MinTauCount=30;P.PsiMin=.02;P.PsiMax=.90;
P.MinCoverage=.70;P.MinValidMuFraction=.40;
P.MinHalfWindows=5; P.MaxHalfDifference=.35; P.MinSplitHalfCoverage=.60;
P.MaxNeighborDeltaChange=.20; P.MaxNeighborCSChange=.20;

P.PreviewFiles=3; P.PreviewStripes=[.15 .18 .22];
P.ReferenceSZ=.18; P.NBootstrap=1000; % manuscript reference; not optimized from task effects
% V12: full EEG-channel renewal audit, subject bootstrap and calibrated controls.
% V13: stratified representative renewal audit; avoid expensive all-channel MDEA.
P.V12AllEEGChannels=false; P.V12PermutationN=99; P.V12ControlN=30;
P.V13RenewalStripes=[.15 .18 .20 .27]; % sensitivity, not selection
P.V13MaxChannelsPerRecording=2; % one temporal + one central
P.V13MaxSamples=60000; % first continuous ~117 s at 512 Hz
P.V13MaxRenewalIntervals=3000; % subsample for permutation only, preserve ordering
P.V13RenewalSeed=20261021;
P.V12MinIntervals=150; P.V12ControlMaxIntervals=800;
P.V12FiveNodeWindows=16; P.V12FiveNodeMaxChannelsPerGroup=2;
P.FactorialStripes=[.15 .18 .20 .22 .27]; % matched broad factorial subset
P.FiveNodeStripes=P.FactorialStripes; % avoids 13x expensive five-node pass
% Tail-model comparison: one representative matched window/channel per recording and stripe.
P.ModelTailQuantile=.25; P.ModelMinTailN=30; P.ModelCompareEnabled=true;

[montage,~]=music2_regions();
P.Temporal=string(montage{1});P.Central=string(montage{3});
P.MaxChannelsT=4;P.MaxChannelsC=5;
nF=numel(files);nS=numel(P.Stripes);
P.UseParallel=common.UseParallel;
copyfile(fullfile(fileparts(OUT),'COHORT_EXCLUSION_AUDIT.txt'),fullfile(OUT,'COHORT_EXCLUSION_AUDIT.txt'));
visibility='off';if common.InteractivePreviews,visibility='on';end
progress.beginStage('Estimator and survival diagnostics',8,nF);
 f=figure('Visible',visibility,'Color','w','Name','Preflight: MDEA entropy fits',...
  'Units','pixels','Position',[40 60 1470 950]);
 t=tiledlayout(f,P.PreviewFiles,numel(P.PreviewStripes),'TileSpacing','loose','Padding','loose');
 title(t,'MDEA scaling and fitted lag ranges','FontSize',17,'FontWeight','bold');
 xlabel(t,'Lag l (log scale)','FontSize',16,'FontWeight','bold');
 ylabel(t,'Diffusion entropy S(l)','FontSize',16,'FontWeight','bold');
 % Fitting fractions are documented in settings; avoid duplicate title.
 for e=1:P.PreviewFiles
  fi=max(1,min(nF,round(1+(e-1)*(nF-1)/max(1,P.PreviewFiles-1))));
  [X,~,labels]=loadEEG(fullfile(files(fi).folder,files(fi).name));
  ch=find(ismember(lower(labels),lower(P.Temporal)),1);
  if isempty(ch),ch=find(ismember(lower(labels),lower(P.Central)),1);end
  if isempty(ch),ch=find(ismember(upper(labels),upper(string([montage{:}]))),1);end
  if isempty(ch)
      for s=1:numel(P.PreviewStripes)
          ax=nexttile(t);text(ax,.5,.5,'No ROI electrodes','HorizontalAlignment','center');axis(ax,'off');
      end
      continue
  end
  W=min(size(X,2),P.WindowSamples);a=max(1,round((size(X,2)-W)*e/(P.PreviewFiles+1)));
  for si=1:numel(P.PreviewStripes)
   ax=nexttile(t);hold(ax,'on');sz=P.PreviewStripes(si);
   try
    [d,info]=MDEAcorrected(X(ch,a:a+W-1),sz,P.Rule,P.ST,P.EN,0);
    if isstruct(info)&&isfield(info,'LogLag')&&isfield(info,'Entropy')
     xx=double(info.LogLag(:));yy=double(info.Entropy(:));g=isfinite(xx)&isfinite(yy);
     % Info.LogLag is log10(lag); display physical lag on logarithmic x-axis.
     lag=10.^xx;
     semilogx(ax,lag(g),yy(g),'k.-','MarkerSize',5);
     xlabel(ax,'');ylabel(ax,'');
     if isfield(info,'FitMask')&&numel(info.FitMask)==numel(xx)
      use=logical(info.FitMask(:))&g;
     else
      use=false(size(xx));lo=max(1,round(P.ST*numel(xx)));hi=min(numel(xx),round(P.EN*numel(xx)));
      use(lo:hi)=true;use=use&g;
     end
     if nnz(use)>=2
      % Render one continuous fitted segment across the observed fit bounds.
      % Only the fitted observations determine the displayed endpoints.
      pp=polyfit(xx(use),yy(use),1);
      xfit=linspace(min(xx(use)),max(xx(use)),200);
      semilogx(ax,10.^xfit,polyval(pp,xfit),'b-','LineWidth',2);
      xline(ax,min(lag(use)),'r--','LineWidth',1.2);
      xline(ax,max(lag(use)),'r--','LineWidth',1.2);
     end
     title(ax,sprintf('SZ %.3f | \\delta %.3f',sz,d),'FontSize',15,'FontWeight','bold');
    else
     text(ax,.05,.5,'No Info.LogLag/Entropy','Units','normalized');
    end
   catch ME
    text(ax,.05,.5,ME.message,'Units','normalized','FontSize',7,'Interpreter','none');
   end
   grid(ax,'on');set(ax,'XScale','log','FontSize',11,'FontName','Arial');
  end
 end

 if common.InteractivePreviews
    assert(strcmp(questdlg('Continue with the fixed Music2 MDEA settings?', ...
        'Scaling fit','Continue','Abort','Continue'),'Continue'),'Preview cancelled.');
 end
 v14SavePreflight(f,OUT,'SUPP_S1_REPRESENTATIVE_MDEA_FITS');close(f);
 f=figure('Visible',visibility,'Color','w','Name','Preflight: survival exponent fits',...
  'Units','pixels','Position',[40 60 1470 950]);
 t=tiledlayout(f,P.PreviewFiles,numel(P.PreviewStripes),'TileSpacing','loose','Padding','loose');
 title(t,'Survival exponent fits (fixed fitting interval: 2-20 samples)','FontSize',17,'FontWeight','bold');
 xlabel(t,'Waiting time \tau (log scale)','FontSize',16,'FontWeight','bold');
 ylabel(t,'Survival \Psi(\tau)','FontSize',16,'FontWeight','bold');
 for e=1:P.PreviewFiles
  fi=max(1,min(nF,round(1+(e-1)*(nF-1)/max(1,P.PreviewFiles-1))));
  [X,~,labels]=loadEEG(fullfile(files(fi).folder,files(fi).name));
  ch=find(ismember(lower(labels),lower(P.Temporal)),1);
  if isempty(ch),ch=find(ismember(lower(labels),lower(P.Central)),1);end
  if isempty(ch),ch=find(ismember(upper(labels),upper(string([montage{:}]))),1);end
  if isempty(ch)
      for s=1:numel(P.PreviewStripes)
          ax=nexttile(t);text(ax,.5,.5,'No ROI electrodes','HorizontalAlignment','center');axis(ax,'off');
      end
      continue
  end
  W=min(size(X,2),P.WindowSamples);a=max(1,round((size(X,2)-W)*e/(P.PreviewFiles+1)));
  for si=1:numel(P.PreviewStripes)
   ax=nexttile(t);hold(ax,'on');sz=P.PreviewStripes(si);
   try
    [~,info]=MDEAcorrected(X(ch,a:a+W-1),sz,P.Rule,P.ST,P.EN,0);
    tau=getTau(info);[mu,r2,lo,hi,npt,span]=muFit(tau,P);
    [u,psi]=survivalPoints(tau);
    if ~isempty(u),loglog(ax,u,psi,'k.-','MarkerSize',5);end
    % Preview is constrained to the same fixed [2,20] interval; it never changes fit boundaries.
    % This visual-only fallback never counts as a valid batch exponent.
    previewMu=mu;previewR2=r2;previewLo=lo;previewHi=hi;
    if ~isfinite(mu)
     [previewMu,previewR2,previewLo,previewHi]=muPreviewFit(tau,P);
    end
    if isfinite(previewMu)
     % Plot only the ACTUAL observed points used by the fit. In particular,
     % do not extend the blue line to nominal tau=2 or 20 when observations
     % at those endpoints are absent. Keep the red nominal boundaries fixed.
     use=u>=P.MuTauStart & u<=P.MuTauEnd & ...
         psi>=P.PsiMin & psi<=P.PsiMax & isfinite(u) & isfinite(psi);
     if nnz(use)>=2
      q=polyfit(log10(u(use)),log10(psi(use)),1);
      xObserved=u(use);
      xfit=logspace(log10(min(xObserved)),log10(max(xObserved)),200);
      loglog(ax,xfit,10.^polyval(q,log10(xfit)),'b-','LineWidth',2);
     end
    end
    % Always show the same two fitted-interval boundaries, including when fit fails.
    xline(ax,P.MuTauStart,'r--','LineWidth',1.1);
    xline(ax,P.MuTauEnd,'r--','LineWidth',1.1);
    valid=isfinite(mu)&&mu>P.MuMin&&mu<P.MuMax&&r2>=P.MuR2Min;
    if valid,status='PASS';else,status='NOT VALID';end
    if isfinite(previewMu)
     title(ax,{sprintf('SZ %.3f | \\mu %.2f',sz,previewMu), ...
       sprintf('R^2 %.3f | %s',previewR2,status)},'FontSize',12,'FontWeight','bold');
    else
     title(ax,sprintf('SZ %.3f | fit unavailable | %s',sz,status),'FontSize',12,'FontWeight','bold');
    end
   catch ME
    text(ax,.05,.5,ME.message,'Units','normalized','Interpreter','none','FontSize',7);
   end
   grid(ax,'on');set(ax,'XScale','log','YScale','log','FontSize',11,'FontName','Arial');
   % S03: identical horizontal range for all nine survival panels.
   % Display limits do not alter the fixed [2,20] regression or its estimates.
   xlim(ax,[1 100]);
   xlabel(ax,'');ylabel(ax,'');
  end
 end
 % Common vertical scale across S03, using the observed automatic limits.
 % No clipping or modification of the survival data or regression.
 s03axes=findobj(f,'Type','axes');
 s03lower=inf;
 for ai=1:numel(s03axes)
  yl=ylim(s03axes(ai));
  if yl(1)>0 && isfinite(yl(1)),s03lower=min(s03lower,yl(1));end
 end
 if isfinite(s03lower) && s03lower>0
  for ai=1:numel(s03axes),ylim(s03axes(ai),[s03lower 1.05]);end
 end
 drawnow;

 if common.InteractivePreviews
    assert(strcmp(questdlg('Continue with the fixed survival interval [2,20]?', ...
        'Survival fit','Continue','Abort','Continue'),'Continue'),'Preview cancelled.');
 end
 v14SavePreflight(f,OUT,'SUPP_S1_REPRESENTATIVE_SURVIVAL_FITS');close(f);
%% Freeze approved fitting settings and prevent silent mismatch.
fitSettings=table(string(P.MuFitMode),P.MuTauStart,P.MuTauEnd,P.MuR2Min,P.MinFitPoints,P.PsiMin,P.PsiMax,...
 'VariableNames',{'Mode','TauStartSamples','TauEndSamples','R2Threshold','MinUniqueTau','PsiMin','PsiMax'});
writetable(fitSettings,fullfile(OUT,'APPROVED_SURVIVAL_FIT_SETTINGS.csv'));
fprintf('Fixed survival fit: %s, tau [%g,%g], R2 >= %.3f (no span gate)\n',char(P.MuFitMode),P.MuTauStart,P.MuTauEnd,P.MuR2Min);

results=music2_map(files,@(file,k)processRecording(file,P),fullfile(OUT,'CHECKPOINTS_ESTIMATOR'),P.UseParallel,progress);
R=vertcat(results{:});assert(~isempty(R),'No recording results');
writetable(R,fullfile(OUT,'RECORDING_STRIPE_RESULTS.csv'));
%% Explicit coverage / failure accounting, including short recordings.
S=table(P.Stripes(:),'VariableNames',{'StripeWidth'});
S.NRecordings=repmat(nF,nS,1);
cols={'CS','MuValidFraction','MeanDelta','VarDelta','ValidWindowFraction','ValidMuMedian','NValidCSWindows','MuFiniteFraction','MuR2PassFraction','MuSpanPassFraction','MuRangePassFraction','CSFirstHalf','CSSecondHalf','CSHalfDifference','CSHalfValid','MedianTauCount','MedianFitPoints','MedianFitDecades','MedianFitR2','MuInsufficientEventsFraction','MuInsufficientPointsFraction','MuFitEstimableFraction',...
  'TailN','TailXmin','TailParetoMu','TailWeibullShape','TailAICPower','TailAICExponential','TailAICWeibull','TailDeltaAICPower'};
for j=1:numel(cols)
 S.(['Median' cols{j}])=nan(nS,1);S.(['N' cols{j}])=zeros(nS,1);
end
S.CSCoverage=zeros(nS,1);S.MuCoverage=zeros(nS,1);S.ShortCount=zeros(nS,1);
S.MissingChannelCount=zeros(nS,1);S.InsufficientWindowCount=zeros(nS,1);S.MDEAFailureCount=zeros(nS,1);
S.SplitHalfCoverage=zeros(nS,1); S.SplitHalfMedianDifference=nan(nS,1);
S.SingleTemporalCSFraction=nan(nS,1);S.MultiTemporalCSCoverage=nan(nS,1);S.NMultiTemporal=zeros(nS,1);
for si=1:nS
 z=R(abs(R.StripeWidth-P.Stripes(si))<1e-10,:);
 for j=1:numel(cols)
  v=z.(cols{j});
  assert(isnumeric(v) || islogical(v), 'Non-numeric summary column: %s', cols{j});
  g=isfinite(v);
  if any(g), S.(['Median' cols{j}])(si)=median(v(g),'omitnan'); end
  S.(['N' cols{j}])(si)=nnz(g);
 end
 S.CSCoverage(si)=mean(isfinite(z.CS));
 S.SplitHalfCoverage(si)=mean(z.CSHalfValid);
 S.SplitHalfMedianDifference(si)=median(z.CSHalfDifference,'omitnan');
 multi=z.NChannelsT>=2;S.NMultiTemporal(si)=nnz(multi);
 if any(multi),S.MultiTemporalCSCoverage(si)=mean(isfinite(z.CS(multi)));end
 if any(isfinite(z.CS)),S.SingleTemporalCSFraction(si)=mean(z.SingleTemporal(isfinite(z.CS)));end
 S.MuCoverage(si)=mean(z.MuValidFraction>=P.MinValidMuFraction);
 S.ShortCount(si)=nnz(z.Reason=="short_recording");
 S.MissingChannelCount(si)=nnz(z.Reason=="missing_channels");
 S.InsufficientWindowCount(si)=nnz(z.Reason=="insufficient_windows");
 S.MDEAFailureCount(si)=sum(z.MDEAFailures);
end
%% Paired-width stability: compare only recordings with finite results at both widths.
% Valid-mu fit span is reported separately; it is NOT a hard gate because
% coarser stripe widths can mechanically create longer waiting-time support.
S.PairedCSChange=nan(nS,1); S.PairedDeltaChange=nan(nS,1);
for si=1:nS
 neigh=setdiff(max(1,si-1):min(nS,si+1),si);
 changesCS=[];changesD=[];
 for sj=neigh
  zi=R(abs(R.StripeWidth-P.Stripes(si))<1e-10,:);
  zj=R(abs(R.StripeWidth-P.Stripes(sj))<1e-10,:);
  [~,ia,ib]=intersect(zi.File,zj.File,'stable');
  ok=isfinite(zi.CS(ia))&isfinite(zj.CS(ib));
  changesCS=[changesCS;abs(zi.CS(ia(ok))-zj.CS(ib(ok)))]; %#ok<AGROW>
  ok=isfinite(zi.MeanDelta(ia))&isfinite(zj.MeanDelta(ib));
  changesD=[changesD;abs(zi.MeanDelta(ia(ok))-zj.MeanDelta(ib(ok)))./max(.05,abs(zi.MeanDelta(ia(ok))))]; %#ok<AGROW>
 end
 S.PairedCSChange(si)=median(changesCS,'omitnan');
 S.PairedDeltaChange(si)=median(changesD,'omitnan');
end
S.PassCSCoverage=S.CSCoverage>=P.MinCoverage;
S.PassSplitHalf=S.SplitHalfCoverage>=P.MinSplitHalfCoverage & ...
 S.SplitHalfMedianDifference<=P.MaxHalfDifference;
S.PassPairedStability=S.PairedCSChange<=P.MaxNeighborCSChange & ...
 S.PairedDeltaChange<=P.MaxNeighborDeltaChange;
S.PassMuQuality=S.MedianMuR2PassFraction>=.40 & S.MedianMuRangePassFraction>=.40;
S.MuSpanAvailability=S.MedianMuSpanPassFraction; % descriptive, not a gate
S.MultiChannelConfirmed=false(nS,1);
for si=1:nS
 z=R(abs(R.StripeWidth-P.Stripes(si))<1e-10 & R.NChannelsT>=2,:);
 if height(z)>=10
  S.MultiChannelConfirmed(si)=mean(isfinite(z.CS))>=P.MinCoverage && ...
   mean(z.CSHalfValid)>=P.MinSplitHalfCoverage;
 end
end
% Stripe selection must NOT depend on CS magnitude, CS availability,
% CS split-half reliability, renewal statistics or AIC model preference.
% Use only MDEA exponent fit quality and stability of delta estimates.
S.PassDeltaStability=S.PairedDeltaChange<=P.MaxNeighborDeltaChange;
S.Reasonable=S.PassMuQuality & S.PassDeltaStability;
% Other flags remain in CSV for descriptive sensitivity analysis only.
S.Decision=repmat("insufficient_evidence",nS,1);
S.Decision(S.Reasonable)="reasonable_candidate";
S.Decision(S.PassCSCoverage&S.PassSplitHalf&S.PassPairedStability&S.PassMuQuality & ...
 ~S.MultiChannelConfirmed)="provisional_single_channel_support";
writetable(S,fullfile(OUT,'STRIPE_DECISION_SUMMARY.csv'));
% Sections S1.2 and S1.3 use recordings with an actual diagnostic window.
% A recording without the required channels has no denominator for mu.
widths=S(:,{'StripeWidth','NRecordings','NMeanDelta','MedianMeanDelta', ...
    'MedianValidMuMedian','MedianMedianFitR2'});
widths.NeighborChangePercent=100*S.PairedDeltaChange;
widths.EligibleRecordings=zeros(nS,1);
widths.MedianAcceptedFraction=nan(nS,1);
for si=1:nS
    hasWindows=abs(R.StripeWidth-S.StripeWidth(si))<1e-10 & R.NWindows>0;
    widths.EligibleRecordings(si)=nnz(hasWindows);
    if any(hasWindows)
        widths.MedianAcceptedFraction(si)=median(R.MuValidFraction(hasWindows),'omitnan');
    end
end
writetable(widths,fullfile(OUT,'S1_STRIPE_DIAGNOSTICS.csv'));
% Explicit audit of channel labels/eligibility, including previously excluded files.
channelAudit=unique(R(:,{'File','Subject','Task','NChannelsT','NChannelsC','SingleTemporal'}),'rows');
writetable(channelAudit,fullfile(OUT,'CHANNEL_ELIGIBILITY_AUDIT.csv'));
% Export candidate-focused subset for inspection without rerunning analysis.
focusMask=ismembertol(R.StripeWidth,P.FocusStripes,1e-8);
writetable(R(focusMask,:),fullfile(OUT,'FOCUS_STRIPE_RECORDING_RESULTS.csv'));
% Exponent QC: these distinct fractions identify the failed gate.
qc=S(:,{'StripeWidth','MedianMuFiniteFraction','MedianMuR2PassFraction','MedianMuSpanPassFraction','MedianMuRangePassFraction','MedianMuValidFraction','MuCoverage','MedianMedianTauCount','MedianMedianFitPoints','MedianMedianFitDecades','MedianMedianFitR2','MedianMuInsufficientEventsFraction','MedianMuInsufficientPointsFraction','MedianMuFitEstimableFraction'});
writetable(qc,fullfile(OUT,'MU_FIT_QC_BY_STRIPE.csv'));
modelRows=R(:,{'File','Subject','Task','StripeWidth','TailN','TailXmin','TailParetoMu','TailWeibullShape','TailAICPower','TailAICExponential','TailAICWeibull','TailBestModel','TailDeltaAICPower'});
writetable(modelRows,fullfile(OUT,'TAIL_MODEL_COMPARISON_BY_RECORDING.csv'));
ModelSummary=table(P.Stripes(:),'VariableNames',{'StripeWidth'});
ModelSummary.NCompared=zeros(nS,1);ModelSummary.PowerPreferred=zeros(nS,1);
ModelSummary.ExponentialPreferred=zeros(nS,1);ModelSummary.WeibullPreferred=zeros(nS,1);
ModelSummary.MedianDeltaAICPower=nan(nS,1);ModelSummary.MedianTailN=nan(nS,1);
for si=1:nS
 z=R(abs(R.StripeWidth-P.Stripes(si))<1e-10,:);valid=isfinite(z.TailDeltaAICPower);
 ModelSummary.NCompared(si)=nnz(valid);
 if any(valid)
  b=z.TailBestModel(valid);ModelSummary.PowerPreferred(si)=mean(b=="power_law");
  ModelSummary.ExponentialPreferred(si)=mean(b=="exponential");
  ModelSummary.WeibullPreferred(si)=mean(b=="weibull");
  ModelSummary.MedianDeltaAICPower(si)=median(z.TailDeltaAICPower(valid));
  ModelSummary.MedianTailN(si)=median(z.TailN(valid));
 end
end
writetable(ModelSummary,fullfile(OUT,'TAIL_MODEL_COMPARISON_SUMMARY.csv'));
% Independently auditable event support and fitting-quality statistics.
writetable(R(:,{'File','StripeWidth','MedianTauCount','MedianFitPoints',...
 'MedianFitDecades','MedianFitR2','MuInsufficientEventsFraction',...
 'MuInsufficientPointsFraction','MuFitEstimableFraction','MuR2PassFraction',...
 'MuSpanPassFraction','MuRangePassFraction','MuValidFraction'}),...
 fullfile(OUT,'MU_FIT_RECORDING_DIAGNOSTICS.csv'));
%% Figures: only saved, no batch popups. Separate renewal not re-run.
F=figure('Visible','off','Color','w','Position',[100 100 1500 520]);
t=tiledlayout(F,1,3,'TileSpacing','compact','Padding','compact');
ax=nexttile(t);plot(ax,S.StripeWidth,S.MedianValidMuMedian,'o-');hold(ax,'on');
yline(ax,P.MuMin,'--');yline(ax,P.MuMax,'--');
xlabel(ax,'Stripe width');ylabel(ax,'Median estimated \mu');title(ax,'A. Exponent plausibility');grid(ax,'on');
ax=nexttile(t);plot(ax,S.StripeWidth,S.MedianMedianFitR2,'o-');hold(ax,'on');
yline(ax,P.MuR2Min,'--');xlabel(ax,'Stripe width');ylabel(ax,'Median R^2');
title(ax,'B. Fit quality');grid(ax,'on');
ax=nexttile(t);plot(ax,S.StripeWidth,S.MedianMedianFitDecades,'o-');hold(ax,'on');
xlabel(ax,'Stripe width');ylabel(ax,'Median fitted decades (descriptive only)');
title(ax,'C. Fit support');grid(ax,'on');
title(t,'Stripe-width fitting diagnostics (CS excluded from selection)','FontSize',15,'FontWeight','bold');
for aa=findobj(F,'Type','axes')'
 xline(aa,P.ReferenceSZ,'--','Color',[.78 .10 .10],'LineWidth',2.0);
 set(aa,'FontName','Arial','FontSize',12,'LineWidth',1,'Box','off');
end
exportgraphics(F,fullfile(OUT,'SUPP_STRIPE_FIT_DIAGNOSTICS.pdf'),'ContentType','vector');
mainPdf=fullfile(OUT,'ALL_FIGURES.pdf');
exportgraphics(F,mainPdf,'ContentType','vector');
exportgraphics(F,fullfile(OUT,'SUPP_STRIPE_FIT_DIAGNOSTICS.jpg'),'Resolution',600);
savefig(F,fullfile(OUT,'SUPP_STRIPE_FIT_DIAGNOSTICS.fig'));close(F);
F=figure('Visible','off','Color','w','Position',[100 100 1400 500]);
t=tiledlayout(F,1,3,'TileSpacing','compact','Padding','compact');
ax=nexttile(t);plot(ax,S.StripeWidth,S.MedianMeanDelta,'o-','LineWidth',1.5);
xlabel(ax,'Stripe width');ylabel(ax,'Median MDEA delta');title(ax,'A. Measured diffusion-entropy exponent');grid(ax,'on');
ax=nexttile(t);plot(ax,S.StripeWidth,S.PairedDeltaChange,'o-','LineWidth',1.5);
yline(ax,P.MaxNeighborDeltaChange,'--');xlabel(ax,'Stripe width');ylabel(ax,'Median matched neighbor relative delta change');title(ax,'B. Delta stability');grid(ax,'on');
ax=nexttile(t);plot(ax,S.StripeWidth,S.MedianValidWindowFraction,'o-','LineWidth',1.5);
xlabel(ax,'Stripe width');ylabel(ax,'Median fraction finite MDEA windows');ylim(ax,[0 1]);title(ax,'C. MDEA availability');grid(ax,'on');
for aa=findobj(F,'Type','axes')'
 xline(aa,P.ReferenceSZ,'--','Color',[.78 .10 .10],'LineWidth',2.0);
 set(aa,'FontName','Arial','FontSize',12,'LineWidth',1,'Box','off');
end
title(t,'Direct MDEA sensitivity (no survival-based selection)','FontSize',15,'FontWeight','bold');
exportgraphics(F,fullfile(OUT,'SUPP_MDEA_DELTA_SENSITIVITY.pdf'),'ContentType','vector');
exportgraphics(F,mainPdf,'ContentType','vector','Append',true);
exportgraphics(F,fullfile(OUT,'SUPP_MDEA_DELTA_SENSITIVITY.jpg'),'Resolution',600);
savefig(F,fullfile(OUT,'SUPP_MDEA_DELTA_SENSITIVITY.fig'));close(F);

save(fullfile(OUT,'STRIPE_RESULTS.mat'),'P','R','S','ModelSummary','files','-v7.3');
fid=fopen(fullfile(OUT,'README_INTERPRETATION.txt'),'w');
fprintf(fid,'MUSIC STRIPE DECISION V8: matched widths + tail distribution model comparison\n');
fprintf(fid,'TAIL MODEL: one matched mid-recording window and first selected channel per recording/stripe.\n');
fprintf(fid,'Tail threshold = empirical 25th percentile; same threshold for three competing models within each sample.\n');
fprintf(fid,'Models fitted to raw tail observations by approximate continuous likelihood: Pareto power law, shifted exponential, shifted Weibull.\n');
fprintf(fid,'AIC is exploratory for integer-valued waiting times; not a formal discrete distribution test.\n');
fprintf(fid,'AIC winner is descriptive and not used as a stripe-size selection gate.\n');
fprintf(fid,'Survival fit mode: %s, tau interval: [%g,%g] samples.\n',char(P.MuFitMode),P.MuTauStart,P.MuTauEnd);
fprintf(fid,'Quality flags: mu in (%g,%g), R2 >= %.3f, at least %d distinct tau. No minimum fit-span gate.\n',P.MuMin,P.MuMax,P.MuR2Min,P.MinFitPoints);
fprintf(fid,'Changing survival fit bounds changes mu estimates; changing R2 threshold changes only QC/pass flags. Neither is evidence that a power law is true.\n');
fprintf(fid,'Mu fitting reports fit span and R2 separately; span is NOT enforced by estimator.\n');
fprintf(fid,'The reported coverage denominator includes ALL recordings, including failures.\n');
fprintf(fid,'CS failures recorded as short_recording, missing_channels, insufficient_windows or MDEA failure.\n');
fprintf(fid,'Candidate classification uses prespecified descriptive gates, not a formal test or optimum.\n');
fprintf(fid,'No stripe is declared optimal; zero candidates means evidence insufficient.\n');
fprintf(fid,'This is a Temporal-Central diagnostic, not the complete five-node network.\n');
fprintf(fid,'Single Temporal channel allowed as proxy; flagged and separated from multi-channel confirmation.\n');
fprintf(fid,'ALL candidate widths use the same 24 temporal windows per recording.\n');
fprintf(fid,'Split-half CS is computed on early and late sets of sampled windows.\n');
fprintf(fid,'Mu span availability is descriptive and NOT a selection gate.\n');
fprintf(fid,'Neighbor differences use matched recordings.\n');
fprintf(fid,'No renewal result or observed CS magnitude is used to choose stripe width.\n');
fprintf(fid,'The preflight MDEA plot requires Info.LogLag and Info.Entropy for visual checking.\n');
fclose(fid);
% Extra model-comparison figure, appended to the combined PDF.
F=figure('Visible','off','Color','w','Position',[100 100 1200 450]);
t=tiledlayout(F,1,2,'TileSpacing','compact');
ax=nexttile(t);plot(ax,ModelSummary.StripeWidth,ModelSummary.PowerPreferred,'o-',...
 ModelSummary.StripeWidth,ModelSummary.ExponentialPreferred,'s-',...
 ModelSummary.StripeWidth,ModelSummary.WeibullPreferred,'^-');
legend(ax,{'Pareto','Exponential','Weibull'},'Location','best');
xlabel(ax,'Stripe width');ylabel(ax,'Fraction best AIC');ylim(ax,[0 1]);grid(ax,'on');
title(ax,'Tail model preference (exploratory)');
ax=nexttile(t);plot(ax,ModelSummary.StripeWidth,ModelSummary.MedianDeltaAICPower,'o-');
yline(ax,0,'--');xlabel(ax,'Stripe width');ylabel(ax,'Median \Delta AIC (Pareto - best)');grid(ax,'on');
title(ax,'Penalty for power-law model');
exportgraphics(F,fullfile(OUT,'TAIL_MODEL_COMPARISON.pdf'),'ContentType','vector');
exportgraphics(F,fullfile(OUT,'TAIL_MODEL_COMPARISON.jpg'),'Resolution',600);
exportgraphics(F,mainPdf,'ContentType','vector','Append',true);close(F);
%% V9: factorial window-duration / overlap / stripe sweep and renewal checks.
% This stage uses matched recording IDs, channel definitions, and deterministic
% within-condition windows. It does NOT treat overlapping windows as independent.
Q=struct;
Q.WindowSeconds=[3.2 6.4 9.6];
Q.OverlapFractions=[0 .50 .75];
Q.Stripes=P.FactorialStripes; % finer sweep is in main stripe-fit stage; no interpolated data
Q.MaxWindowsPerCondition=24; % use Inf to evaluate full window grid (very expensive)
Q.MinCSWindows=6;
Q.MinIntervals=40;
Q.NPermutation=99;  % exploratory sweep only; targeted renewal audit below
Q.NBootstrap=1000;    % subject/recording-level CI, not window-level pseudo-replication
Q.RngSeed=20261021;
Q.Enable=true;
Q.NAgingSurrogates=49; Q.MinSurvivalAtAge=15;
Q.RunRenewalControls=true;
if Q.Enable
 fprintf('V9 factorial sweep: %d files x %d durations x %d overlaps x %d stripes.\n', ...
   nF,numel(Q.WindowSeconds),numel(Q.OverlapFractions),numel(Q.Stripes));

 progress.beginStage('Duration, overlap and stripe diagnostics',14,nF);
 sweepCell=music2_map(files,@(file,k)v9RecordingSweep(file,P,Q,k), ...
    fullfile(OUT,'CHECKPOINTS_FACTORIAL'),P.UseParallel,progress);
 V9=vertcat(sweepCell{:});
 writetable(V9,fullfile(OUT,'V9_FACTORIAL_RECORDING_RESULTS.csv'));
 V9Summary=v9Summarize(V9,Q);
 writetable(V9Summary,fullfile(OUT,'V9_FACTORIAL_SUMMARY.csv'));
 % Only recording-level resampling for uncertainty intervals.
 V9CI=v9Bootstrap(V9,Q);
 writetable(V9CI,fullfile(OUT,'V9_RECORDING_BOOTSTRAP_CI.csv'));
 save(fullfile(OUT,'V9_FACTORIAL_RENEWAL.mat'),'V9','V9Summary','V9CI','Q','-v7.3');
 % CS is EXCLUSIVELY a descriptive supplemental figure, never a gate.
 f9=figure('Visible','off','Color','w','Position',[100 100 1300 800]);
 t9=tiledlayout(f9,2,2,'TileSpacing','compact');
 for oi=1:numel(Q.OverlapFractions)
  ax=nexttile(t9);hold(ax,'on');
  for wi=1:numel(Q.WindowSeconds)
   g=V9Summary.WindowSeconds==Q.WindowSeconds(wi)&abs(V9Summary.Overlap-Q.OverlapFractions(oi))<1e-8;
   plot(ax,V9Summary.Stripe(g),V9Summary.MedianCS(g),'-o','DisplayName',sprintf('%.1f s',Q.WindowSeconds(wi)));
  end
  title(ax,sprintf('T-C correlation | %.0f%% overlap',100*Q.OverlapFractions(oi)));
  xline(ax,P.ReferenceSZ,':','Color',[.35 .35 .35]);
  xlabel(ax,'Stripe width');ylabel(ax,'Median CS');grid(ax,'on');legend(ax,'Location','best');
 end
 ax=nexttile(t9);plot(ax,S.StripeWidth,S.SplitHalfMedianDifference,'o-');
 xlabel(ax,'Stripe width');ylabel(ax,'Median split-half |\Delta CS|');
 title(ax,'T-C stability across recording halves');grid(ax,'on');
 xline(ax,P.ReferenceSZ,':','Color',[.35 .35 .35]);
 exportgraphics(f9,fullfile(OUT,'SUPP_CS_PARAMETER_SENSITIVITY.jpg'),'Resolution',600);
 exportgraphics(f9,fullfile(OUT,'SUPP_CS_PARAMETER_SENSITIVITY.pdf'),'ContentType','vector');
 exportgraphics(f9,mainPdf,'ContentType','vector','Append',true);close(f9);
 % Renewal diagnostics are reported separately and never used for selection.
 fR=figure('Visible','off','Color','w','Position',[100 100 1350 520]);
 tR=tiledlayout(fR,1,3,'TileSpacing','compact');
 ax=nexttile(tR);hold(ax,'on');
 for wi=1:numel(Q.WindowSeconds)
  g=V9Summary.WindowSeconds==Q.WindowSeconds(wi)&abs(V9Summary.Overlap-.5)<1e-8;
  plot(ax,V9Summary.Stripe(g),V9Summary.RenewalPassFraction(g),'-o','DisplayName',sprintf('%.1f s',Q.WindowSeconds(wi)));
 end
 xlabel(ax,'Stripe width');ylabel(ax,'Fraction p >= 0.05');title(ax,'A. Lag-one shuffle test');
 ylim(ax,[0 1]);legend(ax,'Location','best');grid(ax,'on');
 ax=nexttile(tR);hold(ax,'on');
 for si=1:numel(Q.Stripes)
  z=V9(abs(V9.Stripe-Q.Stripes(si))<1e-8,:);
  plot(ax,Q.Stripes(si),median(z.Lag1Spearman,'omitnan'),'o','MarkerSize',7);
 end
 xlabel(ax,'Stripe width');ylabel(ax,'Median lag-one Spearman');title(ax,'B. Interval dependence');grid(ax,'on');
 ax=nexttile(tR);hold(ax,'on');
 for si=1:numel(Q.Stripes)
  z=V9(abs(V9.Stripe-Q.Stripes(si))<1e-8,:);
  plot(ax,Q.Stripes(si),median(z.AgingDistance,'omitnan'),'o','MarkerSize',7);
 end
 xlabel(ax,'Stripe width');ylabel(ax,'Residual-life aging distance');
 title(ax,'C. Aging vs memorylessness (not a renewal test)');grid(ax,'on');
 title(tR,'Interval dependence and aging');
 exportgraphics(fR,fullfile(OUT,'SUPP_RENEWAL_SEPARATE.jpg'),'Resolution',600);
 exportgraphics(fR,fullfile(OUT,'SUPP_RENEWAL_SEPARATE.pdf'),'ContentType','vector');
 exportgraphics(fR,mainPdf,'ContentType','vector','Append',true);close(fR);
 % Paired subject summaries: first average within subject, then summarize.
 subjSummary=groupsummary(V9,{'Subject','WindowSeconds','Overlap','Stripe'},'median', ...
  {'CS','MedianMu','MedianR2','MedianFitSpan','Lag1Spearman','AgingDistance'});
 writetable(subjSummary,fullfile(OUT,'SUPP_SUBJECT_LEVEL_SUMMARY.csv'));
 fid=fopen(fullfile(OUT,'V9_METHODS_AND_LIMITATIONS.txt'),'w');
 fprintf(fid,'V10 factorial sweep: window durations in seconds [3.2,6.4,9.6], overlaps [0,.5,.75], stripes [.15,.18,.20,.22,.27].\n');
 fprintf(fid,'Per recording and condition, at most 24 windows are sampled across the full valid start grid. The full grid respects requested overlap.\n');
 fprintf(fid,'CS is correlation across windows of temporal and central median MDEA exponents. It is NOT the full five-node manuscript network.\n');
 fprintf(fid,'Renewal diagnostic: successive waiting-time lag-one Spearman correlation vs permutation of intervals, using first recognized temporal channel in one central window.\n');
 fprintf(fid,'Earlier EEG nonrenewal findings are compatible with this analysis. Renewal results are NOT a stripe-size decision criterion.\n');
 fprintf(fid,'Renewal pass = permutation p >= 0.05: failure to reject interval exchangeability. Multiple-testing adjustment required for inferential claims.\n');
 fprintf(fid,'Aging surrogate sequence test compares median next interval after long vs short preceding interval, against shuffled intervals.\n');
 fprintf(fid,'Aging: conditional survival P(T>a+t | T>a) computed directly from empirical waiting times; compared to exponential memoryless prediction. Aging alone does not prove renewal.\n');
 fprintf(fid,'Bootstrap resamples subjects as clusters; all their recordings remain together.\n');
 fprintf(fid,'The 0.75 overlap condition has strongly dependent windows; compare reliability, not nominal sample counts.\n');
 fprintf(fid,'V10 is a bounded full-cohort sweep, not a full nested optimization or proof of renewal.\n');
 fclose(fid);
end
%% V12: publication-oriented renewal validation (independent of stripe choice).
% Empirical interval shuffling is the exact conditional renewal null for order
% dependence, but it cannot test renewal aging alone: marginal residual-life
% curves are identical after shuffling. We therefore compare age-conditioned
% next-interval distributions, and calibrate against simulated iid and
% dependent controls. No renewal result enters the stripe-selection score.
fprintf('\nV13: stratified representative EEG renewal validation...\n');
V12=table(); representativeTau=[]; representativeStripe=NaN;
% One recording per participant and task code, chosen deterministically;
% prevents one participant or condition dominating expensive renewal tests.

progress.beginStage('Interval order and aging',6,nF);
audits=music2_map(files,@(file,k)renewalRecording(file,k,P),fullfile(OUT,'CHECKPOINTS_RENEWAL'),P.UseParallel,progress);
for fi=1:nF
    if ~isempty(audits{fi}.rows),V12=[V12;audits{fi}.rows];end %#ok<AGROW>
    if isempty(representativeTau)&&~isempty(audits{fi}.tau)
        representativeTau=audits{fi}.tau; representativeStripe=P.ReferenceSZ;
    end
end
assert(~isempty(V12),'No renewal intervals available for S5.');
% Representative residual-life aging: theoretical iid renewal prediction is
% determined by the empirical marginal waiting-time survival, not exponential.
% A single observed marginal cannot prove independence; sequence-order tests
% and controls are therefore reported separately.
if ~isempty(representativeTau)
 tau=double(representativeTau(:));tau=tau(isfinite(tau)&tau>0);
 ages=unique(max(1,round(prctile(tau,[0 25 50 70]))));
 tgrid=linspace(0,prctile(tau,85),80);
 fAge=figure('Visible','off','Color','w','Position',[80 80 1050 670]);
 ax=axes(fAge);hold(ax,'on');
 for jj=1:numel(ages)
  a=ages(jj);den=mean(tau>a);
  if den<.05,continue;end
  conditional=arrayfun(@(t)mean(tau>a+t)/den,tgrid);
  plot(ax,tgrid,conditional,'LineWidth',1.6,'DisplayName',sprintf('Age = %.0f samples',a));
 end
 xlabel(ax,'Additional waiting time (samples)');
 ylabel(ax,'P(T > a+t | T > a)');
 title(ax,sprintf('Representative empirical renewal-aging curves (stripe %.2f)',representativeStripe));
 legend(ax,'Location','northeast');grid(ax,'on');
 subtitle(ax,'Aging is expected even for iid nonexponential renewal intervals; not a renewal-independence test');
 v11SaveFigure(fAge,OUT,'SUPP_V13_RENEWAL_AGING_CURVES',mainPdf);
end
if ~isempty(V12)
 writetable(V12,fullfile(OUT,'V12_ALL_CHANNEL_RENEWAL_TESTS.csv'));
 % Equal weighting: channel -> recording -> subject, then subjects.
 K=groupsummary(V12,{'Subject','File','Stripe'},'median',...
  {'Lag1','Lag2','RenewalAgingDeviation'});
 writetable(K,fullfile(OUT,'V12_RECORDING_RENEWAL_MEDIANS.csv'));
 S=groupsummary(K,{'Subject','Stripe'},'median',...
  {'median_Lag1','median_Lag2','median_RenewalAgingDeviation'});
 writetable(S,fullfile(OUT,'V12_SUBJECT_RENEWAL_MEDIANS.csv'));
 % Holm correction across the entire prespecified family of renewal tests;
 % exploratory due to within-subject correlation. Subject-level inference
 % is provided by cluster bootstrap below, not channel-level p values.
 for col={'Lag1P','Lag2P','JointOrderP','ConditionalNextP','RenewalAgingP','StationarityP'}
  nm=col{1};V12.([nm 'Holm'])=v12Holm(V12.(nm));
 end
 writetable(V12,fullfile(OUT,'V12_ALL_CHANNEL_RENEWAL_TESTS_WITH_HOLM.csv'));
 % Section S2 reports two distinct summaries. Pool sequences for one, and
 % give each musician equal weight after within-recording medians for the other.
 % RenewalAgingP tests the absolute difference in conditional log medians.
 % ConditionalNextP is an additional rank-based test and is not used here.
 order=table(P.V13RenewalStripes(:),'VariableNames',{'StripeWidth'});
 nw=height(order);
 order.Permutations=repmat(P.V12PermutationN,nw,1);
 order.MinimumPossibleP=1./(order.Permutations+1);
 order.JointHolmFamilySize=repmat(nnz(isfinite(V12.JointOrderPHolm)),nw,1);
 order.MedianHolmFamilySize=repmat(nnz(isfinite(V12.RenewalAgingPHolm)),nw,1);
 vals=nan(nw,6);
 for wi=1:nw
     sw=order.StripeWidth(wi);
     rows=V12(abs(V12.Stripe-sw)<1e-8,:);
     vals(wi,:)=[height(rows),nnz(abs(S.Stripe-sw)<1e-8), ...
         median(rows.Lag1,1,'omitnan'),median(rows.Lag2,1,'omitnan'), ...
         nnz(rows.JointOrderPHolm<.05),nnz(rows.RenewalAgingPHolm<.05)];
 end
 order=[order array2table(vals,'VariableNames',{'NSequences','NMusicians', ...
     'SequenceMedianLag1','SequenceMedianLag2','JointHolmRejections','MedianHolmRejections'})];
 [hasWidth,refIndex]=ismembertol(order.StripeWidth,P.Stripes(:),1e-8);
 assert(all(hasWidth),'An interval-order width is missing from the bootstrap grid.');
 measures={'Lag1','Lag2','ConditionalLogMedianDifference'};
 f=figure('Visible','off','Color','w','Position',[50 50 1550 1150]);
 t=tiledlayout(f,2,2,'Padding','loose','TileSpacing','loose');
 met={'median_median_Lag1','median_median_Lag2','median_median_RenewalAgingDeviation'};
 ylab={'Lag-one interval correlation','Lag-two interval correlation','Conditional aging-order deviation'};
 for k=1:3
  ax=nexttile(t);hold(ax,'on');sub=unique(S.Subject);
  for j=1:numel(sub)
   z=S(S.Subject==sub(j),:);plot(ax,z.Stripe,z.(met{k}),'-o','Color',[.75 .75 .75]);
  end
  med=nan(numel(P.Stripes),1);lo=med;hi=med;
  for j=1:numel(P.Stripes)
   z=S(abs(S.Stripe-P.Stripes(j))<1e-8,:);v=z.(met{k});v=v(isfinite(v));
   if isempty(v),continue;end
   med(j)=median(v);[lo(j),hi(j)]=v12SubjectCI(v,P.NBootstrap,400+j+k);
  end
  % Export the same bootstrap estimates used in Figure S5, without resampling twice.
  order.(['MusicianMedian' measures{k}])=med(refIndex);
  order.([measures{k} 'Lower95'])=lo(refIndex);
  order.([measures{k} 'Upper95'])=hi(refIndex);
  errorbar(ax,P.Stripes(isfinite(med)&isfinite(lo)&isfinite(hi)),med(isfinite(med)&isfinite(lo)&isfinite(hi)),med(isfinite(med)&isfinite(lo)&isfinite(hi))-lo(isfinite(med)&isfinite(lo)&isfinite(hi)),hi(isfinite(med)&isfinite(lo)&isfinite(hi))-med(isfinite(med)&isfinite(lo)&isfinite(hi)),'ko-','LineWidth',1.5,'MarkerFaceColor','k');
  xlabel(ax,'Stripe size');ylabel(ax,ylab{k});grid(ax,'on');
  title(ax,sprintf('%c. Musician bootstrap 95%% CI','A'+k-1));
 end
 % Fourth panel: same observed residual-life aging data as the separate source figure.
 writetable(order,fullfile(OUT,'S2_INTERVAL_ORDER.csv'));
 residual=zeros(0,4);
 ax=nexttile(t);hold(ax,'on');
 if ~isempty(representativeTau)
  tau=double(representativeTau(:));tau=tau(isfinite(tau)&tau>0);
  ages=unique(max(1,round(prctile(tau,[0 25 50 70]))));
  tgrid=linspace(0,prctile(tau,85),80);
  for jj=1:numel(ages)
   a=ages(jj);den=mean(tau>a);if den<.05,continue;end
   conditional=arrayfun(@(tt)mean(tau>a+tt)/den,tgrid);
   nGrid=numel(tgrid);
   residual=[residual;repmat([representativeStripe a],nGrid,1), ...
       tgrid(:),conditional(:)]; %#ok<AGROW>
   plot(ax,tgrid,conditional,'LineWidth',1.6,'DisplayName',sprintf('Age = %.0f',a));
  end
  legend(ax,'Location','best','FontSize',10);
 else
  text(ax,.5,.5,'Aging data unavailable','Units','normalized','HorizontalAlignment','center');
 end
 xlabel(ax,'Additional waiting time (samples)');
 ylabel(ax,'P(T > a+t | T > a)');
 title(ax,'D. Representative residual-life aging');grid(ax,'on');
 for aa=findobj(f,'Type','axes')'
  set(aa,'FontName','Arial','FontSize',12,'LineWidth',1,'Box','off');
 end
 title(t,'Stratified EEG renewal audit (not a stripe-selection test)', ...
  'FontName','Arial','FontSize',17,'FontWeight','bold');
 v11SaveFigure(f,OUT,'SUPP_V12_RENEWAL_SUBJECT_BOOTSTRAP',mainPdf);
 writetable(array2table(residual,'VariableNames',{'StripeWidth','AgeSamples', ...
     'AdditionalSamples','ConditionalSurvival'}),fullfile(OUT,'S2_RESIDUAL_LIFE.csv'));
end

progress.beginStage('Five-region stripe check',2,nF);
parts=music2_map(files,@(file,k)fiveNodeRecording(file,P),fullfile(OUT,'CHECKPOINTS_FIVE_NODE'),P.UseParallel,progress);
F5=vertcat(parts{:});
 if ~isempty(F5)
  writetable(F5,fullfile(OUT,'V12_FIVE_NODE_CS_SENSITIVITY.csv'));
  G5=groupsummary(F5,{'Subject','Stripe'},'median',{'MeanSignedCS','MedianAbsCS','NEdges'});
  writetable(G5,fullfile(OUT,'V12_FIVE_NODE_CS_SUBJECT.csv'));
  f=figure('Visible','off','Color','w','Position',[60 60 1250 500]);
  t=tiledlayout(f,1,2,'Padding','compact','TileSpacing','compact');
  mm={'median_MeanSignedCS','median_MedianAbsCS'};
  yy={'Mean signed five-node edge CS','Median absolute five-node edge CS'};
  for k=1:2
   ax=nexttile(t);hold(ax,'on');
   for j=1:numel(P.FiveNodeStripes)
    z=G5(abs(G5.Stripe-P.FiveNodeStripes(j))<1e-8,:);
    v=z.(mm{k});v=v(isfinite(v));if isempty(v),continue;end
    [lo,hi]=v12SubjectCI(v,P.NBootstrap,910+j+k);
    errorbar(ax,P.FiveNodeStripes(j),median(v),median(v)-lo,hi-median(v),'ko','MarkerFaceColor','k');
   end
   xlabel(ax,'Stripe size');ylabel(ax,yy{k});grid(ax,'on');
  end
  title(t,'Five-node CS sensitivity (supplement only; not stripe selection)');
  v11SaveFigure(f,OUT,'SUPP_V12_FIVE_NODE_CS',mainPdf);
 end

progress.beginStage('Simulated renewal controls',2,1);
% Positive and negative control power / false-positive calibration.
[C,counts]=v12Controls(P.V12ControlN,P.V12ControlMaxIntervals,P.V12MinIntervals);
writetable(C,fullfile(OUT,'V12_RENEWAL_CONTROL_CALIBRATION.csv'));
writetable(counts,fullfile(OUT,'S2_CONTROLS.csv'));
f=figure('Visible','off','Color','w','Position',[80 80 1500 620]);
t=tiledlayout(f,1,2,'Padding','loose','TileSpacing','loose');
ax=nexttile(t);bar(ax,categorical(C.Model),C.JointRejectFraction);ylim(ax,[0 1]);
ylabel(ax,'Joint order test rejection fraction');title(ax,'A. Null calibration and detection power');
ax=nexttile(t);bar(ax,categorical(C.Model),C.AgingRejectFraction);ylim(ax,[0 1]);
ylabel(ax,'Conditional aging-order rejection fraction');title(ax,'B. Renewal-aging order test');
title(t,'Renewal and dependent-process controls', ...
 'FontName','Arial','FontSize',17,'FontWeight','bold');
for aa=findobj(f,'Type','axes')'
 set(aa,'FontName','Arial','FontSize',13,'LineWidth',1,'Box','off');
 xtickangle(aa,20);
end
v11SaveFigure(f,OUT,'SUPP_V12_RENEWAL_CONTROLS',mainPdf);
fid=fopen(fullfile(OUT,'V12_INTERPRETATION_AND_LIMITATIONS.txt'),'w');
fprintf(fid,'The order tests examine dependence between successive waiting times.\n');
fprintf(fid,'Aging residual-life curves alone cannot discriminate iid renewal from shuffled intervals because they depend on the marginal distribution.\n');
fprintf(fid,'Conditional-next-interval aging order test compares dependence on previous-interval age, with shuffled intervals as the renewal null.\n');
fprintf(fid,'Representative audit: one recording per musician and task, up to one temporal and one central channel, four stripe widths, bounded continuous segment.\n');
fprintf(fid,'Musicians are the resampling units. Both musicians in each pair have separate identifiers.\n');
fprintf(fid,'Holm channel-level p values are exploratory because channels and repeated recordings are dependent.\n');
fprintf(fid,'Positive control: iid heavy-tailed intervals. Negative controls: alternating and autoregressive log intervals.\n');
fprintf(fid,'CS magnitude and renewal never enter stripe selection. Full five-node manuscript CS is NOT recomputed by V12.\n');
fprintf(fid,'Fitted power laws remain exploratory: no exact discrete-tail GOF bootstrap has been implemented.\n');
fprintf(fid,'V13 deliberately avoids all-channel full-recording MDEA; representative selection is stratified, not exhaustive.\n');
fclose(fid);

progress.update(1);
end

function out=renewalRecording(file,fi,P)
V12=table();representativeTau=[];
subject=musicianCode(file.name);
  [XX,~,labs]=loadEEG(fullfile(file.folder,file.name));

  temporal=find(ismember(upper(string(labs)),upper(P.Temporal)));
  central=find(ismember(upper(string(labs)),upper(P.Central)));
  idx=unique([temporal(1:min(1,numel(temporal)));central(1:min(1,numel(central)))],'stable');
  idx=idx(1:min(P.V13MaxChannelsPerRecording,numel(idx)));
  for ci=idx(:)'
   x=double(XX(ci,:));x=x(1:min(numel(x),P.V13MaxSamples));
   if any(~isfinite(x))||numel(x)<256||max(x)==min(x),continue;end
   for si=1:numel(P.V13RenewalStripes)
    stripe=P.V13RenewalStripes(si);
    try
     [~,infostr]=MDEAcorrected(x,stripe,P.Rule,P.ST,P.EN,0);
     tau=getTau(infostr);
     if isempty(representativeTau) && abs(stripe-P.ReferenceSZ)<1e-8 && numel(tau)>200
      representativeTau=tau(:);
     end
     % Use a contiguous central subset for costly permutations.
     % report full event count separately. Not a replacement for full-sequence tests.
     nAll=numel(tau);
     if nAll>P.V13MaxRenewalIntervals
      first=floor((nAll-P.V13MaxRenewalIntervals)/2)+1;
      tau=tau(first:first+P.V13MaxRenewalIntervals-1);
     end
     a=v12RenewalValidation(tau,P.V12PermutationN,P.V13RenewalSeed+fi*10000+ci*100+si,P.V12MinIntervals);
     row=table(string(file.name),subject,string(labs(ci)),stripe,...
      a.N,a.Lag1,a.Lag2,a.P1,a.P2,a.PJoint,a.PCond,a.AgingD,a.AgingP,...
      a.Age,a.StationarityP,a.Valid,...
      'VariableNames',{'File','Subject','Channel','Stripe','NIntervals',...
      'Lag1','Lag2','Lag1P','Lag2P','JointOrderP','ConditionalNextP',...
      'RenewalAgingDeviation','RenewalAgingP','AgeThreshold','StationarityP','Valid'});
     row.FullIntervalCount=nAll;
     V12=[V12;row]; %#ok<AGROW>
    catch ME
     fprintf('V13 skip %s / %s / %.3f: %s\n',file.name,char(labs(ci)),stripe,ME.message);
    end
   end
  end

out=struct('rows',V12,'tau',representativeTau);
end

function [subject,task]=musicianCode(filename)
tk=regexp(filename,'^D(\d+)_B(\d+)_T(\d+)','tokens','once','ignorecase');
assert(~isempty(tk),'Invalid recording name %s',filename);
subject="P_D"+string(str2double(tk{1}))+"_M"+string(str2double(tk{2}));
task=string(sprintf('T%02d',str2double(tk{3})));
end

function F5=fiveNodeRecording(file,P)
[XX,fs,labs]=loadEEG(fullfile(file.folder,file.name));
subject=musicianCode(file.name);
P5=P;P5.Stripes=P.FiveNodeStripes;r=v12FiveNode(XX,fs,labs,P5);
n=numel(P.FiveNodeStripes);
F5=table(repmat(string(file.name),n,1),repmat(subject,n,1),P.FiveNodeStripes(:), ...
    r.NNodes,r.NEdges,r.MeanSignedCS,r.MedianAbsCS, ...
    'VariableNames',{'File','Subject','Stripe','NNodes','NEdges','MeanSignedCS','MedianAbsCS'});
end

function [X,fs,labels]=loadEEG(path)
 [X,fs,~,chanlocs,EEG]=read_set_file(path);X=double(X);
 assert(size(X,3)==1,'Expected one continuous recording in %s',path);
 if ~isempty(chanlocs)&&isstruct(chanlocs)&&isfield(chanlocs,'labels')
  labels=string({chanlocs.labels})';
 elseif isstruct(EEG)&&isfield(EEG,'chanlocs')&&isfield(EEG.chanlocs,'labels')
  labels=string({EEG.chanlocs.labels})';
 else,error('Missing channel labels: %s',path);end
 if numel(labels)~=size(X,1),error('Channel label count mismatch');end
end

function v14SavePreflight(f,out,name)
 % Save exactly the accepted fitting examples before closing the GUI.
 % All panels represent measured curves; no smoothing or interpolation.
 try
  set(f,'Color','w','InvertHardcopy','off');
  exportgraphics(f,fullfile(out,[name '.jpg']),'Resolution',600);
  exportgraphics(f,fullfile(out,[name '.pdf']),'ContentType','vector');
  savefig(f,fullfile(out,[name '.fig']));
 catch ME
  error('Music2:PreflightExport','Could not export %s: %s',name,ME.message);
 end
end

function R=processRecording(file,P)
 [subj,task]=musicianCode(file.name);
 nS=numel(P.Stripes);
 names={'File','Subject','Task','StripeWidth','CS','NValidCSWindows','MeanDelta','VarDelta',...
  'MuValidFraction','ValidMuMedian','ValidWindowFraction','MDEAFailures','Reason','NWindows','NChannelsT','NChannelsC','SingleTemporal','MuFiniteFraction','MuR2PassFraction','MuSpanPassFraction','MuRangePassFraction','CSFirstHalf','CSSecondHalf','CSHalfDifference','CSHalfValid','MedianTauCount','MedianFitPoints','MedianFitDecades','MedianFitR2','MuInsufficientEventsFraction','MuInsufficientPointsFraction','MuFitEstimableFraction',...
  'TailN','TailXmin','TailParetoMu','TailWeibullShape','TailAICPower','TailAICExponential','TailAICWeibull','TailBestModel','TailDeltaAICPower'};
 % Derive types from the actual names so adding diagnostic columns cannot
 % silently break table construction again.
 types=repmat({'double'},1,numel(names));
 types(ismember(names,{'File','Subject','Task','Reason','TailBestModel'}))={'string'};
 types(ismember(names,{'SingleTemporal','CSHalfValid'}))={'logical'};
 assert(numel(types)==numel(names),'Internal table schema mismatch');
 R=table('Size',[nS numel(names)],'VariableTypes',types,'VariableNames',names);
 R.MedianTauCount=nan(nS,1);R.MedianFitPoints=nan(nS,1);
 R.MedianFitDecades=nan(nS,1);R.MedianFitR2=nan(nS,1);
 R.MuInsufficientEventsFraction=zeros(nS,1);
 R.MuInsufficientPointsFraction=zeros(nS,1);
 R.MuFitEstimableFraction=zeros(nS,1);
 R.TailN(:)=NaN;R.TailXmin(:)=NaN;R.TailParetoMu(:)=NaN;R.TailWeibullShape(:)=NaN;
 R.TailAICPower(:)=NaN;R.TailAICExponential(:)=NaN;R.TailAICWeibull(:)=NaN;
 R.TailDeltaAICPower(:)=NaN;R.TailBestModel(:)="not_estimable";
 R.File(:)=string(file.name);R.Subject(:)=subj;R.Task(:)=task;R.StripeWidth=P.Stripes(:);
 R.CS(:)=NaN;R.MeanDelta(:)=NaN;R.VarDelta(:)=NaN;R.MuValidFraction(:)=0;
 R.ValidMuMedian(:)=NaN;R.ValidWindowFraction(:)=0;R.Reason(:)="unknown";
 R.SingleTemporal(:)=false; R.CSFirstHalf(:)=NaN; R.CSSecondHalf(:)=NaN; R.CSHalfDifference(:)=NaN; R.CSHalfValid(:)=false; R.MuFiniteFraction(:)=0; R.MuR2PassFraction(:)=0; R.MuSpanPassFraction(:)=0; R.MuRangePassFraction(:)=0;
 try,[X,~,labels]=loadEEG(fullfile(file.folder,file.name));
 catch ME,R.Reason(:)="load_error: "+string(ME.message);return;end
 idxT=find(ismember(lower(labels),lower(P.Temporal)));
 idxC=find(ismember(lower(labels),lower(P.Central)));
 if numel(idxT)>P.MaxChannelsT,idxT=idxT(unique(round(linspace(1,numel(idxT),P.MaxChannelsT))));end
 if numel(idxC)>P.MaxChannelsC,idxC=idxC(unique(round(linspace(1,numel(idxC),P.MaxChannelsC))));end
 R.NChannelsT(:)=numel(idxT);R.NChannelsC(:)=numel(idxC);
 R.SingleTemporal(:)=numel(idxT)==1;
 if numel(idxT)<P.MinTemporalChannels||numel(idxC)<P.MinCentralChannels
  R.Reason(:)="missing_channels";return;end
 L=size(X,2);W=P.WindowSamples;
 if L<W,R.Reason(:)="short_recording";return;end
 % Construct a common full-recording grid, then use a denser grid only for focus widths.
 startsBase=unique(round(linspace(1,L-W+1,min(P.MaxWindows,L-W+1))));
 startsFocus=unique(round(linspace(1,L-W+1,min(P.FocusMaxWindows,L-W+1))));
 if numel(startsBase)<P.MinCSWindows,R.Reason(:)="insufficient_windows";return;end
 allCh=unique([idxT(:);idxC(:)]);map=zeros(size(X,1),1);map(allCh)=1:numel(allCh);
 for si=1:nS
  sz=P.Stripes(si);
  if any(abs(sz-P.FocusStripes)<1e-9),starts=startsFocus;else,starts=startsBase;end
  nW=numel(starts);R.NWindows(si)=nW;
  d=nan(numel(allCh),nW);mu=nan(numel(allCh),nW);
  valid=false(numel(allCh),nW);r2OK=false(numel(allCh),nW);
  spanOK=false(numel(allCh),nW);rangeOK=false(numel(allCh),nW);fail=0;
  tauCount=nan(numel(allCh),nW);fitPoints=nan(numel(allCh),nW);
  fitSpan=nan(numel(allCh),nW);fitR2=nan(numel(allCh),nW);
  for ci=1:numel(allCh)
   for wi=1:nW
    seg=X(allCh(ci),starts(wi):starts(wi)+W-1);
    if any(~isfinite(seg))||max(seg)==min(seg),continue;end
    try,[v,info]=MDEAcorrected(seg,sz,P.Rule,P.ST,P.EN,0);
    catch,fail=fail+1;continue;end
    if isscalar(v)&&isfinite(v),d(ci,wi)=v;end
    tau=getTau(info);
    % Identical channel and temporal window for all candidate widths.
    % This is a raw waiting-time likelihood comparison, not a fit to
    % correlated empirical survival ordinates.
    if P.ModelCompareEnabled && ci==1 && wi==ceil(nW/2)
     model=compareTailModels(tau,P);
     R.TailN(si)=model.n;R.TailXmin(si)=model.xmin;
     R.TailParetoMu(si)=model.mu;R.TailWeibullShape(si)=model.shape;
     R.TailAICPower(si)=model.aic(1);R.TailAICExponential(si)=model.aic(2);
     R.TailAICWeibull(si)=model.aic(3);R.TailBestModel(si)=model.best;
     R.TailDeltaAICPower(si)=model.deltaPower;
    end
    tauCount(ci,wi)=numel(tau);
    [m,r2,~,~,npt,span]=muFit(tau,P);
    fitPoints(ci,wi)=npt;fitSpan(ci,wi)=span;fitR2(ci,wi)=r2;
    if isfinite(m),mu(ci,wi)=m;end
    r2OK(ci,wi)=isfinite(r2)&&r2>=P.MuR2Min;
    spanOK(ci,wi)=isfinite(span);
    rangeOK(ci,wi)=isfinite(m)&&m>P.MuMin&&m<P.MuMax;
    valid(ci,wi)=rangeOK(ci,wi)&&r2OK(ci,wi)&&npt>=P.MinFitPoints;
   end
  end
  a=median(d(map(idxT),:),1,'omitnan')';b=median(d(map(idxC),:),1,'omitnan')';
  good=isfinite(a)&isfinite(b);ng=nnz(good);cs=NaN;
  if ng>=P.MinCSWindows&&std(a(good))>0&&std(b(good))>0
   c=corrcoef(a(good),b(good));cs=c(1,2);
  end
  % Early and late halves of the window indices, using the SAME window centers for every SZ.
  mid=floor(nW/2);
  [c1,n1]=halfCorr(a(1:mid),b(1:mid),P.MinHalfWindows);
  [c2,n2]=halfCorr(a(mid+1:end),b(mid+1:end),P.MinHalfWindows);
  R.CSFirstHalf(si)=c1;R.CSSecondHalf(si)=c2;
  if isfinite(c1)&&isfinite(c2)
   R.CSHalfDifference(si)=abs(c1-c2);
   R.CSHalfValid(si)=true;
  end
  R.CS(si)=cs;R.NValidCSWindows(si)=ng;
  R.MeanDelta(si)=mean([a;b],'omitnan');R.VarDelta(si)=var([a;b],0,'omitnan');
  R.MedianTauCount(si)=median(tauCount(:),'omitnan');
  R.MedianFitPoints(si)=median(fitPoints(:),'omitnan');
  R.MedianFitDecades(si)=median(fitSpan(:),'omitnan');
  R.MedianFitR2(si)=median(fitR2(:),'omitnan');
  R.MuInsufficientEventsFraction(si)=mean(tauCount(:)<P.MinTauCount,'omitnan');
  R.MuInsufficientPointsFraction(si)=mean(tauCount(:)>=P.MinTauCount & fitPoints(:)<P.MinFitPoints);
  R.MuFitEstimableFraction(si)=mean(isfinite(mu(:)));
  R.MuValidFraction(si)=nnz(valid)/numel(valid);
  R.MuFiniteFraction(si)=nnz(isfinite(mu))/numel(mu);
  R.MuR2PassFraction(si)=nnz(r2OK)/numel(mu);
  R.MuSpanPassFraction(si)=nnz(spanOK)/numel(mu);
  R.MuRangePassFraction(si)=nnz(rangeOK)/numel(mu);
  mm=mu(valid);if ~isempty(mm),R.ValidMuMedian(si)=median(mm);end
  R.ValidWindowFraction(si)=mean(isfinite(d(:)));R.MDEAFailures(si)=fail;
  if isfinite(cs),R.Reason(si)="ok";
  elseif ng<P.MinCSWindows,R.Reason(si)="insufficient_valid_mdea_windows";
  else,R.Reason(si)="zero_delta_variance";end
 end
end

function tau=getTau(info)
% The first sample initializes diffusion. Only actual transitions define gaps.
tau=diff(double(info.StartEvent(:)));tau=tau(isfinite(tau)&tau>0);
end
function [u,psi]=survivalPoints(tau)
 tau=double(tau(:));tau=tau(isfinite(tau)&tau>0);
 if isempty(tau),u=[];psi=[];return;end
 [u,~,ic]=unique(tau);counts=accumarray(ic,1);
 psi=flipud(cumsum(flipud(counts)))/numel(tau);
end
function [mu,r2,lo,hi,npt,span]=muFit(tau,P)
 mu=NaN;r2=NaN;lo=NaN;hi=NaN;npt=0;span=NaN;
 if numel(tau)<P.MinTauCount,return;end
 if isfield(P,'MuFitMode')&&P.MuFitMode=="manual"
  [mu,r2,lo,hi,npt,span]=muManualFit(tau,P);
  % Keep the estimate for display, but validity is checked separately.
  return;
 end
 [u,psi]=survivalPoints(tau);
 g=psi>=P.PsiMin&psi<=P.PsiMax&u>0;
 u=u(g);psi=psi(g);n=numel(u);if n<P.MinFitPoints,return;end
 % Bound the cost of the quality search without altering its log-scale support.
 if n>100
  pick=unique(round(linspace(1,n,100)));u=u(pick);psi=psi(pick);n=numel(u);
 end
 % Select the longest estimable fit interval independently of quality gates.
 % This avoids the V6 circularity: previously mu/r2/span were NaN unless
 % ALL three gates passed, so separate QC fractions were identical.
 % Prefer the broadest available interval (at least MinFitPoints); report
 % R2, exponent, span separately, even when they fail their thresholds.
 x=log10(u);y=log10(psi);
 sx=[0;cumsum(x)];sy=[0;cumsum(y)];sxx=[0;cumsum(x.^2)];...
 sxy=[0;cumsum(x.*y)];syy=[0;cumsum(y.^2)];
 best=-Inf;
 for i=1:n-P.MinFitPoints+1
  for j=n:-1:i+P.MinFitPoints-1
   sp=x(j)-x(i);if sp<=best,break;end
   nn=j-i+1;Sx=sx(j+1)-sx(i);Sy=sy(j+1)-sy(i);
   Sxx=sxx(j+1)-sxx(i);Sxy=sxy(j+1)-sxy(i);Syy=syy(j+1)-syy(i);
   den=Sxx-Sx^2/nn;tot=Syy-Sy^2/nn;
   if den<=eps||tot<=eps,continue;end
   slope=(Sxy-Sx*Sy/nn)/den;
   if slope>=0,continue;end
   rr=max(-Inf,min(1,(Sxy-Sx*Sy/nn)^2/(den*tot)));
   mu=1-slope;r2=rr;lo=u(i);hi=u(j);npt=nn;span=sp;
   best=sp;break;
  end
 end
 % A broad-fit diagnostic is not evidence of a true power law. Users must
 % inspect curvature / alternate intervals in the interactive preflight.

end
function [mu,r2,lo,hi,npt,span]=muManualFit(tau,P)
 mu=NaN;r2=NaN;lo=NaN;hi=NaN;npt=0;span=NaN;
 [u,psi]=survivalPoints(tau);
 use=u>=P.MuTauStart&u<=P.MuTauEnd&psi>=P.PsiMin&psi<=P.PsiMax;
 if nnz(use)<P.MinFitPoints,return;end
 x=log10(u(use));y=log10(psi(use));q=polyfit(x,y,1);
 ss=sum((y-mean(y)).^2);if ss<=eps,return;end
 mu=1-q(1);r2=1-sum((y-polyval(q,x)).^2)/ss;
 lo=min(u(use));hi=max(u(use));npt=nnz(use);span=log10(hi/lo);
end
function [mu,r2,lo,hi]=muPreviewFit(tau,P)
 % Display-only fallback: never contributes to MuValidFraction or stripe choice.
 mu=NaN;r2=NaN;lo=NaN;hi=NaN;
 [u,psi]=survivalPoints(tau);
 g=u>0&psi>=P.PsiMin&psi<=P.PsiMax;
 if P.MuFitMode=="manual",g=g&u>=P.MuTauStart&u<=P.MuTauEnd;end
 u=u(g);psi=psi(g);if numel(u)<P.MinFitPoints,return;end
 % Use broad central candidate so even nonpassing fits are inspectable.
 lo=u(1);hi=u(end);x=log10(u);y=log10(psi);
 q=polyfit(x,y,1);ss=sum((y-mean(y)).^2);
 if ss<=eps,return;end
 mu=1-q(1);r2=1-sum((y-polyval(q,x)).^2)/ss;
end
function x=tern(cond,a,b)
 if cond,x=a;else,x=b;end
end

function [c,n]=halfCorr(a,b,minN)
 good=isfinite(a)&isfinite(b);n=nnz(good);c=NaN;
 if n>=minN && std(a(good))>0 && std(b(good))>0
  z=corrcoef(a(good),b(good));c=z(1,2);
 end
end

function M=compareTailModels(tau,P)
 M=struct('n',NaN,'xmin',NaN,'mu',NaN,'shape',NaN,...
  'aic',nan(1,3),'best',"not_estimable",'deltaPower',NaN);
 tau=double(tau(:));tau=tau(isfinite(tau)&tau>0);
 if numel(tau)<P.ModelMinTailN,return;end
 xmin=prctile(tau,100*P.ModelTailQuantile);
 x=tau(tau>=xmin);n=numel(x);
 M.n=n;M.xmin=xmin;
 if n<P.ModelMinTailN || xmin<=0 || numel(unique(x))<4,return;end
 % Continuous approximations for integer waiting times. All three models
 % are conditioned on the same xmin and fitted to the same tail sample.
 y=x-xmin;z=max(y,.5); % half-sample continuity correction for discrete tau
 den=sum(log(x/xmin));
 if den<=0,return;end
 alpha=n/den;M.mu=alpha+1;
 llP=n*log(alpha)-n*log(xmin)-(alpha+1)*den;
 rate=1/max(mean(y),eps);
 llE=n*log(rate)-rate*sum(y);
 % Weibull excess-time fit: shape k, scale lambda; k<1 is stretched exp.
 obj=@(q) weibullNegLogLik(z,exp(q(1)),exp(q(2)));
 q0=[0,log(max(mean(z),.5))];
 opts=optimset('Display','off','MaxIter',150,'MaxFunEvals',300);
 q=fminsearch(obj,q0,opts);
 k=exp(q(1));lambda=exp(q(2));llW=-obj(q);
 M.shape=k;
 M.aic=[2-2*llP,2-2*llE,4-2*llW];
 if any(~isfinite(M.aic)),return;end
 [best,idx]=min(M.aic);M.deltaPower=M.aic(1)-best;
 labels=["power_law","exponential","weibull"];M.best=labels(idx);
end
function v=weibullNegLogLik(z,k,lambda)
 if ~isfinite(k)||~isfinite(lambda)||k<.05||k>10||lambda<=0
  v=realmax/1e100;return;
 end
 a=z./lambda;
 if any(~isfinite(a))||any(a<=0),v=realmax/1e100;return;end
 v=-(numel(z)*log(k)-numel(z)*k*log(lambda)+...
   (k-1)*sum(log(z))-sum(a.^k));
 if ~isfinite(v),v=realmax/1e100;end
end


function T=v9RecordingSweep(file,P,Q,fi)
 names={'File','Subject','Task','WindowSeconds','Overlap','Stripe','NWindows','NValidWindows', ...
  'CS','MedianMu','MedianR2','MedianFitSpan','MuValidFraction','TauCount', ...
  'Lag1Spearman','RenewalPermutationP','RenewalPass','AgingDistance','AgingAtAge','AgingSurrogateP','AgingSurrogateZ','Reason'};
 types=repmat({'double'},1,numel(names));
 types(ismember(names,{'File','Subject','Task','Reason'}))={'string'};
 types(ismember(names,{'RenewalPass'}))={'logical'};
 n=numel(Q.WindowSeconds)*numel(Q.OverlapFractions)*numel(Q.Stripes);
 T=table('Size',[n numel(names)],'VariableTypes',types,'VariableNames',names);
 T.File(:)=string(file.name);T.Reason(:)="not_processed";
 T.CS(:)=NaN;T.MedianMu(:)=NaN;T.MedianR2(:)=NaN;T.MedianFitSpan(:)=NaN;
 T.Lag1Spearman(:)=NaN;T.RenewalPermutationP(:)=NaN;T.AgingDistance(:)=NaN;
 T.AgingAtAge(:)=NaN;T.AgingSurrogateP(:)=NaN;T.AgingSurrogateZ(:)=NaN;T.MuValidFraction(:)=NaN;
 [~,stem]=fileparts(file.name);
 [subj,task]=musicianCode(file.name);
 T.Subject(:)=subj;T.Task(:)=task;
 row=0;
 for wi=1:numel(Q.WindowSeconds)
  for oi=1:numel(Q.OverlapFractions)
   for si=1:numel(Q.Stripes)
    row=row+1;T.WindowSeconds(row)=Q.WindowSeconds(wi);
    T.Overlap(row)=Q.OverlapFractions(oi);T.Stripe(row)=Q.Stripes(si);
   end
  end
 end
 try,[X,fs,labels]=loadEEG(fullfile(file.folder,file.name));
 catch ME,T.Reason(:)="load_error: "+string(ME.message);return;end
 idxT=find(ismember(lower(labels),lower(P.Temporal)));
 idxC=find(ismember(lower(labels),lower(P.Central)));
 if numel(idxT)<P.MinTemporalChannels||numel(idxC)<P.MinCentralChannels
  T.Reason(:)="missing_channels";return;
 end
 idxT=idxT(1:min(numel(idxT),P.MaxChannelsT));
 idxC=idxC(1:min(numel(idxC),P.MaxChannelsC));
 row=0;
 for wi=1:numel(Q.WindowSeconds)
  W=round(Q.WindowSeconds(wi)*fs);
  for oi=1:numel(Q.OverlapFractions)
   ov=Q.OverlapFractions(oi);
   for si=1:numel(Q.Stripes)
    row=row+1;sz=Q.Stripes(si);
    if W<128||W>size(X,2),T.Reason(row)="short_recording";continue;end
    hop=max(1,round(W*(1-ov)));
    starts=1:hop:(size(X,2)-W+1);
    if numel(starts)>Q.MaxWindowsPerCondition
     starts=starts(unique(round(linspace(1,numel(starts),Q.MaxWindowsPerCondition))));
    end
    nW=numel(starts);T.NWindows(row)=nW;
    a=nan(nW,1);b=nan(nW,1);mm=nan(nW,1);rr=nan(nW,1);ss=nan(nW,1);
    % Use all recognized selected temporal and central channels
    % per window, with all five stripes on identical starts.
    ac=idxT;mc=idxC; % use all selected temporal/central channels
    central=ceil(nW/2);tauCentral=[];
    for k=1:nW
     av=nan(numel(ac),1);mv=nan(numel(mc),1);
     for c=1:numel(ac)
      x=X(ac(c),starts(k):starts(k)+W-1);
      if any(~isfinite(x))||max(x)==min(x),continue;end
      try
       [av(c),info]=MDEAcorrected(x,sz,P.Rule,P.ST,P.EN,0);
       if c==1
        tau=getTau(info);
        [mu,r2,~,~,np,span]=muFit(tau,P);
        mm(k)=mu;rr(k)=r2;ss(k)=span;
        if k==central,tauCentral=tau;end
       end
      catch
      end
     end
     for c=1:numel(mc)
      x=X(mc(c),starts(k):starts(k)+W-1);
      if any(~isfinite(x))||max(x)==min(x),continue;end
      try,mv(c)=MDEAcorrected(x,sz,P.Rule,P.ST,P.EN,0);catch,end
     end
     a(k)=median(av,'omitnan');b(k)=median(mv,'omitnan');
    end
    good=isfinite(a)&isfinite(b);T.NValidWindows(row)=nnz(good);
    if nnz(good)>=Q.MinCSWindows&&std(a(good))>0&&std(b(good))>0
     C=corrcoef(a(good),b(good));T.CS(row)=C(1,2);
    end
    T.MedianMu(row)=median(mm,'omitnan');T.MedianR2(row)=median(rr,'omitnan');
    T.MedianFitSpan(row)=median(ss,'omitnan');
    T.MuValidFraction(row)=mean(isfinite(mm)&mm>P.MuMin&mm<P.MuMax&rr>=P.MuR2Min);
    T.TauCount(row)=numel(tauCentral);
    [rho,pval,dist,age,ap,az]=v9Renewal(tauCentral,Q,fi,row);
    T.Lag1Spearman(row)=rho;T.RenewalPermutationP(row)=pval;
    T.RenewalPass(row)=isfinite(pval)&&pval>=.05;
    T.AgingDistance(row)=dist;T.AgingAtAge(row)=age;
    T.AgingSurrogateP(row)=ap;T.AgingSurrogateZ(row)=az;
    if isfinite(T.CS(row)),T.Reason(row)="ok";else,T.Reason(row)="insufficient_cs_windows";end
   end
  end
 end
end

function [rho,pval,dist,age,ap,az]=v9Renewal(tau,Q,fi,row)
 % Renewal compatibility: exchangeable intervals vs serially ordered data.
 % Aging statistic compares ordered residual-life curves with a surrogate
 % renewal realization. Aging relative to an exponential is NOT renewal evidence.
 rho=NaN;pval=NaN;dist=NaN;age=NaN;ap=NaN;az=NaN;
 tau=double(tau(:));tau=tau(isfinite(tau)&tau>0);
 if numel(tau)<Q.MinIntervals,return;end
 rs=RandStream('mt19937ar','Seed',Q.RngSeed+fi*1000+row);
 rho=corr(tau(1:end-1),tau(2:end),'Type','Spearman');
 if ~isfinite(rho),return;end
 rnull=nan(Q.NPermutation,1);
 for b=1:Q.NPermutation
  yy=tau(randperm(rs,numel(tau)));
  rnull(b)=corr(yy(1:end-1),yy(2:end),'Type','Spearman');
 end
 pval=(1+nnz(abs(rnull)>=abs(rho)))/(1+Q.NPermutation);
 age=max(1,round(prctile(tau,35)));
 alive=tau(tau>age);
 if numel(alive)<Q.MinSurvivalAtAge,return;end
 tgrid=unique(max(1,round(prctile(tau,[20 35 50 65 80]))));
 empirical=arrayfun(@(t)mean(tau>age+t)/max(mean(tau>age),eps),tgrid);
 memoryless=arrayfun(@(t)mean(tau>t),tgrid);
 dist=max(abs(empirical-memoryless));
 % Under an iid renewal process, shuffling the INTERVALS leaves this
 % marginal aging statistic unchanged. It is therefore not a valid
 % order-sensitive renewal test. Instead use lag-one serial dependence
 % above and a sequence-sensitive aged-count test below.
 observed=agedCountStatistic(tau,age);
 null=nan(Q.NAgingSurrogates,1);
 for b=1:Q.NAgingSurrogates
  yy=tau(randperm(rs,numel(tau)));
  null(b)=agedCountStatistic(yy,age);
 end
 null=null(isfinite(null));
 if numel(null)>=20 && isfinite(observed)
  ap=(1+nnz(abs(null-median(null))>=abs(observed-median(null))))/(1+numel(null));
  az=(observed-mean(null))/max(std(null),eps);
 end
end
function z=agedCountStatistic(tau,age)
 % Compare successive waiting intervals following an unusually long interval.
 % A renewal iid sequence has no systematic effect of the previous interval
 % on the next one; this statistic is sensitive to sequence dependence.
 previous=tau(1:end-1);following=tau(2:end);
 high=previous>=age;low=previous<age;
 if nnz(high)<8||nnz(low)<8,z=NaN;return;end
 z=median(following(high))-median(following(low));
end

function S=v9Summarize(T,Q)
 n=numel(Q.WindowSeconds)*numel(Q.OverlapFractions)*numel(Q.Stripes);
 S=table('Size',[n 11],'VariableTypes',repmat({'double'},1,11), ...
 'VariableNames',{'WindowSeconds','Overlap','Stripe','NRecordings','CSCoverage', ...
 'MedianCS','MedianMu','MedianR2','MedianFitSpan','RenewalTestCoverage','RenewalPassFraction'});
 row=0;
 for wi=1:numel(Q.WindowSeconds)
  for oi=1:numel(Q.OverlapFractions)
   for si=1:numel(Q.Stripes)
    row=row+1;g=T.WindowSeconds==Q.WindowSeconds(wi)& ...
      abs(T.Overlap-Q.OverlapFractions(oi))<1e-8&abs(T.Stripe-Q.Stripes(si))<1e-8;
    z=T(g,:);S.WindowSeconds(row)=Q.WindowSeconds(wi);
    S.Overlap(row)=Q.OverlapFractions(oi);S.Stripe(row)=Q.Stripes(si);
    S.NRecordings(row)=height(z);S.CSCoverage(row)=mean(isfinite(z.CS));
    S.MedianCS(row)=median(z.CS,'omitnan');S.MedianMu(row)=median(z.MedianMu,'omitnan');
    S.MedianR2(row)=median(z.MedianR2,'omitnan');
    S.MedianFitSpan(row)=median(z.MedianFitSpan,'omitnan');
    ok=isfinite(z.RenewalPermutationP);
    S.RenewalTestCoverage(row)=mean(ok);
    if any(ok),S.RenewalPassFraction(row)=mean(z.RenewalPass(ok));
    else,S.RenewalPassFraction(row)=NaN;end
   end
  end
 end
end

function C=v9Bootstrap(T,Q)
 % Cluster bootstrap: draw subjects, then retain all their recordings.
 S=v9Summarize(T,Q);C=S(:,{'WindowSeconds','Overlap','Stripe'});
 C.NSubjects=zeros(height(S),1);
 C.MedianCSLow=nan(height(S),1);C.MedianCSHigh=nan(height(S),1);
 C.MedianMuLow=nan(height(S),1);C.MedianMuHigh=nan(height(S),1);
 rs=RandStream('mt19937ar','Seed',Q.RngSeed+100000);
 for i=1:height(S)
  g=T.WindowSeconds==S.WindowSeconds(i)&abs(T.Overlap-S.Overlap(i))<1e-8& ...
    abs(T.Stripe-S.Stripe(i))<1e-8;
  z=T(g,:);subjects=unique(z.Subject);subjects=subjects(~ismissing(subjects));
  n=numel(subjects);C.NSubjects(i)=n;if n<4,continue;end
  bootCS=nan(Q.NBootstrap,1);bootMu=nan(Q.NBootstrap,1);
  for b=1:Q.NBootstrap
   draw=randi(rs,n,n,1);indices=[];
   for k=1:n,indices=[indices;find(z.Subject==subjects(draw(k)))];end %#ok<AGROW>
   bootCS(b)=median(z.CS(indices),'omitnan');
   bootMu(b)=median(z.MedianMu(indices),'omitnan');
  end
  bootCS=bootCS(isfinite(bootCS));bootMu=bootMu(isfinite(bootMu));
  if numel(bootCS)>10
   C.MedianCSLow(i)=prctile(bootCS,2.5);C.MedianCSHigh(i)=prctile(bootCS,97.5);
  end
  if numel(bootMu)>10
   C.MedianMuLow(i)=prctile(bootMu,2.5);C.MedianMuHigh(i)=prctile(bootMu,97.5);
  end
 end
end

function v11SaveFigure(f,out,name,pdf)
 exportgraphics(f,fullfile(out,[name '.jpg']),'Resolution',600);
 exportgraphics(f,fullfile(out,[name '.pdf']),'ContentType','vector');
 exportgraphics(f,pdf,'ContentType','vector','Append',true);
 savefig(f,fullfile(out,[name '.fig']));close(f);
end

function a=v12RenewalValidation(tau,B,seed,minN)
 a=struct('N',numel(tau),'Lag1',NaN,'Lag2',NaN,'P1',NaN,'P2',NaN,...
 'PJoint',NaN,'PCond',NaN,'AgingD',NaN,'AgingP',NaN,'Age',NaN,'StationarityP',NaN,'Valid',false);
 tau=double(tau(:));tau=tau(isfinite(tau)&tau>0);a.N=numel(tau);
 if numel(tau)<minN,return;end
 % Log intervals are more stable under extreme tails; Spearman is invariant.
 z=log(tau);n=numel(z);rs=RandStream('mt19937ar','Seed',mod(seed,2^31-1));
 a.Lag1=corr(z(1:end-1),z(2:end),'Type','Spearman');
 a.Lag2=corr(z(1:end-2),z(3:end),'Type','Spearman');
 % Conditional renewal aging: under iid intervals the distribution of the
 % NEXT interval is independent of whether the previous interval was long.
 a.Age=median(tau);flag=tau(1:end-1)>a.Age;
 if nnz(flag)<20||nnz(~flag)<20,return;end
 next=z(2:end);a.AgingD=abs(median(next(flag))-median(next(~flag)));
 % Rank-based conditional-order test complements median difference.
 ranks=tiedrank(next);a.PCond=NaN;
 obsCond=abs(mean(ranks(flag))-mean(ranks(~flag)))/n;
 obsJoint=max(abs([a.Lag1 a.Lag2]));
 obsStat=abs(mean(z(1:floor(n/2)))-mean(z(floor(n/2)+1:end)));
 null1=zeros(B,1);null2=null1;nullD=null1;nullC=null1;nullS=null1;
 for b=1:B
  perm=z(randperm(rs,n));
  null1(b)=corr(perm(1:end-1),perm(2:end),'Type','Spearman');
  null2(b)=corr(perm(1:end-2),perm(3:end),'Type','Spearman');
  f=perm(1:end-1)>median(perm);nx=perm(2:end);
  nullD(b)=abs(median(nx(f))-median(nx(~f)));
  rr=tiedrank(nx);nullC(b)=abs(mean(rr(f))-mean(rr(~f)))/n;
  nullS(b)=abs(mean(perm(1:floor(n/2)))-mean(perm(floor(n/2)+1:end)));
 end
 a.P1=(1+nnz(abs(null1)>=abs(a.Lag1)))/(B+1);
 a.P2=(1+nnz(abs(null2)>=abs(a.Lag2)))/(B+1);
 a.PJoint=(1+nnz(max(abs([null1 null2]),[],2)>=obsJoint))/(B+1);
 a.AgingP=(1+nnz(nullD>=a.AgingD))/(B+1);
 a.PCond=(1+nnz(nullC>=obsCond))/(B+1);
 a.StationarityP=(1+nnz(nullS>=obsStat))/(B+1);
 a.Valid=true;
end
function p=v12Holm(p)
 out=nan(size(p));ix=find(isfinite(p));if isempty(ix),p=out;return;end
 [s,o]=sort(p(ix));m=numel(s);q=cummax((m-(0:m-1)').*s(:));
 v=min(1,q);out(ix(o))=v;p=out;
end
function [lo,hi]=v12SubjectCI(v,B,seed)
 v=double(v(:));v=v(isfinite(v));lo=NaN;hi=NaN;
 if numel(v)<3,return;end
 rs=RandStream('mt19937ar','Seed',seed);boot=nan(B,1);
 for b=1:B,boot(b)=median(v(randi(rs,numel(v),[numel(v) 1])));end
 ci=prctile(boot,[2.5 97.5]);lo=ci(1);hi=ci(2);
end
function [C,counts]=v12Controls(B,N,minN)
 % Repeated simulations: false-positive rate for iid renewal and sensitivity
 % for correlated nonrenewal, using the same diagnostic code.
 models=["IID_Pareto","IID_Weibull","Alternating","Log_AR1"];
 C=table(models',zeros(4,1),zeros(4,1),zeros(4,1),...
  'VariableNames',{'Model','JointRejectFraction','AgingRejectFraction','ConditionalRejectFraction'});
 rs=RandStream('mt19937ar','Seed',18021988);
 nRep=B;Ptest=99;
 counts=table(models',repmat(B,4,1),repmat(N,4,1),repmat(Ptest,4,1), ...
     zeros(4,1),zeros(4,1),'VariableNames',{'Model','NSequences','IntervalsPerSequence', ...
     'Permutations','JointLagRejectCount','ConditionalMedianRejectCount'});
 for j=1:4
  q=zeros(nRep,3);
  for r=1:nRep
   u=rand(rs,N,1);u=max(u,1e-10);
   switch j
    case 1,tau=ceil((1-u).^(-1/1.7));
    case 2,tau=ceil(10*(-log(u)).^(1/.7));
    case 3
     z=randn(rs,N,1);z(2:2:end)=z(2:2:end)+1.2;
     z(1:2:end)=z(1:2:end)-1.2;tau=ceil(exp(2+z));
    otherwise
     z=zeros(N,1);epsi=randn(rs,N,1);
     for i=2:N,z(i)=.75*z(i-1)+sqrt(1-.75^2)*epsi(i);end
     tau=ceil(exp(2+z));
   end
   a=v12RenewalValidation(tau,Ptest,100000*j+r,minN);
   assert(a.Valid,'An interval-order control lacked enough valid intervals.');
   q(r,:)=[a.PJoint<.05,a.AgingP<.05,a.PCond<.05];
  end
  C.JointRejectFraction(j)=mean(q(:,1));
  C.AgingRejectFraction(j)=mean(q(:,2));
  counts.JointLagRejectCount(j)=sum(q(:,1));
  counts.ConditionalMedianRejectCount(j)=sum(q(:,2));
  C.ConditionalRejectFraction(j)=mean(q(:,3));
 end
end

function R=v12FiveNode(X,fs,labels,P)

 [montage,~]=music2_regions();
 names=cellfun(@string,montage,'UniformOutput',false);
 idx=cell(1,5);
 for g=1:5
  q=find(ismember(upper(string(labels)),upper(names{g})));
  idx{g}=q(1:min(numel(q),P.V12FiveNodeMaxChannelsPerGroup));
 end
 R=struct('NNodes',zeros(numel(P.Stripes),1),'NEdges',zeros(numel(P.Stripes),1),...
  'MeanSignedCS',nan(numel(P.Stripes),1),'MedianAbsCS',nan(numel(P.Stripes),1));
 W=round(6.4*fs);if W>size(X,2),return;end
 starts=unique(round(linspace(1,size(X,2)-W+1,P.V12FiveNodeWindows)));
 for si=1:numel(P.Stripes)
  d=nan(numel(starts),5);
  for g=1:5
   for w=1:numel(starts)
    v=nan(numel(idx{g}),1);
    for c=1:numel(idx{g})
     x=X(idx{g}(c),starts(w):starts(w)+W-1);
     if any(~isfinite(x))||max(x)==min(x),continue;end
     try,v(c)=MDEAcorrected(x,P.Stripes(si),P.Rule,P.ST,P.EN,0);catch,end
    end
    if ~isempty(v),d(w,g)=median(v,'omitnan');end
   end
  end
  valid=sum(isfinite(d),1)>=8;R.NNodes(si)=nnz(valid);
  edges=[];
  for a=1:4
   for b=a+1:5
    ok=isfinite(d(:,a))&isfinite(d(:,b));
    if nnz(ok)>=8 && std(d(ok,a))>0 && std(d(ok,b))>0
     c=corrcoef(d(ok,a),d(ok,b));edges(end+1)=c(1,2); %#ok<AGROW>
    end
   end
  end
  R.NEdges(si)=numel(edges);
  if ~isempty(edges),R.MeanSignedCS(si)=mean(edges);R.MedianAbsCS(si)=median(abs(edges));end
 end
end

function music2_assemble(M,S)
% Use the original vector figure handles for every page, including S7.
F=fullfile(M,'UNIFIED_PUBLICATION','SUPPLEMENTARY');
if ~isfolder(F),mkdir(F);end
assert(isfile(fullfile(M,'COHORT_EXCLUSION_AUDIT.txt'))&&isfile(fullfile(S,'COHORT_EXCLUSION_AUDIT.txt')), ...
    'Missing cohort audit in the analysis folder.');
V=fullfile(M,'UNIFIED_PUBLICATION','STATISTICAL_VALIDATION');
labels={'S01_MDEA_SCALING','S02_STRIPE_VALIDATION','S03_SURVIVAL_FITS', ...
    'S04_MATCHED_STRIPE_CS','S05_RENEWAL_DEPENDENCE_AGING','S06_RENEWAL_CONTROLS','S07_GLOBAL_MULTIPLICITY'};
src={fullfile(S,'SUPP_S1_REPRESENTATIVE_MDEA_FITS'),'', ...
    fullfile(S,'SUPP_S1_REPRESENTATIVE_SURVIVAL_FITS'),fullfile(M,'UNIFIED_VALIDATION',labels{4}), ...
    fullfile(S,'SUPP_V12_RENEWAL_SUBJECT_BOOTSTRAP'),fullfile(S,'SUPP_V12_RENEWAL_CONTROLS'),fullfile(V,labels{7})};
combined=fullfile(F,'ALL_SUPPLEMENTARY_FIGURES.pdf');
for k=1:numel(labels)
    base=fullfile(F,labels{k});
    if k==2
        f=stripePanels(readtable(fullfile(S,'STRIPE_DECISION_SUMMARY.csv')));
        savefig(f,[base '.fig']);
        exportgraphics(f,[base '.pdf'],'ContentType','vector');
        exportgraphics(f,[base '.jpg'],'Resolution',600);
    else
        for ext={'.pdf','.jpg','.fig'}
            copyfile([src{k} ext{1}],[base ext{1}]);
        end
        f=openfig([base '.fig'],'new','invisible');
    end
    exportgraphics(f,combined,'ContentType','vector','Append',k>1);
    close(f);
end
fid=fopen(fullfile(F,'FIGURE_NOTES.txt'),'w');
fprintf(fid,'%s\n', ...
    'S1 and S3 illustrate the separate 10,000-sample diagnostic windows. The primary 6.4 s estimator is checked in MDEA_WINDOW_DIAGNOSTICS during the main analysis.', ...
    'S2 summarizes the estimator and waiting-time fits separately. S3 uses observed points in the nominal 2 to 20 sample interval.', ...
    'S4 uses the primary five-region rules across all nine geometries. Stripe 0.18 is reused. PRIMARY_SUPPLEMENT_EXACT_MATCH is an internal consistency check.', ...
    'S5 uses one temporal and one central channel when available, with musician identifiers that retain the position within the pair.', ...
    'S6 compares the interval procedures under four simulated models, with 30 realizations each.', ...
    'S7 compares six-task within-edge BH with global BH and BY across finite edge-task-geometry tests.');
fclose(fid);
end

function f=stripePanels(S)
f=figure('Visible','off','Color','w','Position',[100 100 1540 970]);
tl=tiledlayout(f,2,3,'TileSpacing','loose','Padding','loose');
v={'MedianMeanDelta','PairedDeltaChange','MedianValidWindowFraction', ...
    'MedianValidMuMedian','MedianMedianFitR2','MedianMedianFitDecades'};
ttl={'A. Scaling exponent','B. Neighboring widths','C. MDEA coverage', ...
    'D. Waiting-time exponent','E. Survival fit','F. Fitted span'};
yl={'Median \delta','Median relative change in \delta','Fraction of finite estimates', ...
    'Median accepted \mu','Median survival R^2','Median span (decades)'};
for i=1:6
    ax=nexttile(tl);
    plot(ax,S.StripeWidth,S.(v{i}),'-o','LineWidth',1.8,'Color',[.11 .32 .52]);
    xline(ax,.18,'--','Color',[.74 .23 .07],'LineWidth',1.6);
    set(ax,'FontName','Arial','FontSize',13,'Box','off');
    xlabel(ax,'Stripe width');ylabel(ax,yl{i});title(ax,ttl{i});
    if i==3,ylim(ax,[0 1.03]);end
    if i==5,yline(ax,.90,':');end
end
title(tl,'Stripe-width sensitivity    |    Dashed line at 0.18','FontName','Arial','FontSize',17);
end

%% Synthetic checks

function Music2_selftest()
% Check the revised paths on synthetic data in an isolated temporary folder.
% No participant data or source files are changed. No outputs are published.
prior=rng;restore=onCleanup(@()rng(prior)); %#ok<NASGU>
folder=tempname;mkdir(folder);
discard=onCleanup(@()rmdir(folder,'s')); %#ok<NASGU>
p=music2_progress(43);clean=onCleanup(p.dispose); %#ok<NASGU>
p.beginStage('Synthetic checks',4,4);
[montage,names,edges,I,J,req,codes]=music2_regions();
assert(isequal(codes,{'T','F','C','P','O'}));
assert(isequal(edges,{'T-F','T-C','T-P','T-O','F-C','F-P','F-O','C-P','C-O','P-O'}));
assert(isequal([I' J'],nchoosek(1:5,2)));
music2_test_window_diagnostics();p.update(1);
music2_test_slow(false);p.update(2);
music2_test_task_inference();p.update(3);
f=music2_scalp_figure(montage,names);close(f);
d=linspace(-.30,.35,60)';d(7)=NaN;d(41)=-1.9;
Z=table(repmat(6.4,60,1),repmat(.50,60,1),repelem((1:6)',10), ...
    repmat(string(edges(:)),6,1),d, ...
    'VariableNames',{'WindowSeconds','Overlap','Task','Edge','MeanDeltaCS'});
f=music2_network_figure(Z,[6.4 .50],edges);
assert(numel(findall(f,'Tag','Music2NetworkNode'))==30);
assert(numel(findall(f,'Tag','Music2NodeLabel'))==30);
assert(numel(findall(f,'Tag','Music2EdgeLabel'))==60);
exportgraphics(f,fullfile(folder,'synthetic_network.pdf'),'ContentType','vector');
close(f);
p.update(4);
% Small .set pair at 128 Hz. Drop a temporal electrode from the task file.
% The other four ROIs have exactly the required coverage.
s=RandStream('mt19937ar','Seed',97115);
for t=0:1
    labels={};
    for g=1:5
        labels=[labels montage{g}(1:req(g)-(g==1 && t==1))]; %#ok<AGROW>
    end
    EEG=struct;EEG.srate=128;EEG.chanlocs=struct('labels',labels);
    EEG.data=single(filter(1,[1 -.70],randn(s,numel(labels),128*(65-6*t)),[],2));
    save(fullfile(folder,sprintf('D01_B01_T%02d_ICApruned.set',t)),'EEG','-mat');
end
files=dir(fullfile(folder,'*.set'));
[~,order]=sort({files.name});files=files(order);
cfg=Music2_settings();P=music2_parameters(cfg,false);
P.SweepWindowSeconds=6.4;P.SweepOverlaps=[.50 .75];
P.RobustMinShiftSeconds=5;P.RobustNSurrogates=6;
[results,R,C,raw,plv,spec]=music2_cohort(files,P,folder,p);
assert(height(R)==40 && height(C)==120 && height(raw)==120 && height(plv)==360 && height(spec)==180);
assert(nnz(R.ShiftStatus=="ROI below channel threshold")==8);
assert(all(ismember(R.Edge,edges))&&all(R.Musician==1));
assert(all(isfinite(R.SignedCS(R.Task==0))));
p.beginStage('Synthetic file checks',3,3);
D=fullfile(folder,'FULL_COHORT_ROBUSTNESS');
music2_audit(files,results,R,P,D);
U=readtable(fullfile(D,'EDGE_DENOMINATORS_BY_TASK.csv'));
row=U(U.Task==-1 & U.Overlap==.5,:);
assert(row.ExpectedEdges==20 && row.ChannelThreshold==4 && row.MatchedRawAndCS==16);
p.update(1);
v=readtable(fullfile(D,'PLV_ALL_EDGES_ALL_GEOMETRIES.csv'),'TextType','string');
assert(isequal(v.Band(1:3),["Theta";"Alpha";"Beta"])&&all(v.Edge(1:3)=="T-F"));
assert(max(abs(v.PLV(1:3)-results{1}{1}.PLV(1,:)'))<1e-10);
p.update(2);
loaded=music2_map(files,@(~,~)error('Checkpoint unexpectedly missed.'),fullfile(D,'CHECKPOINTS'),false,p);
assert(isequaln(loaded{1}.rows,results{1})&&isequaln(loaded{2}.rows,results{2}));
p.update(3);
p.beginStage('Synthetic figure exports',1,1);
% Exercise all eight figure paths, including a condition with a long CI.
% This folder is removed at the end of this test.
V=fullfile(folder,'UNIFIED_PUBLICATION','STATISTICAL_VALIDATION');mkdir(V);
T=table(["Coordination";"Call-and-response";"Familiar";"Unfamiliar";"Improvisation";"Listening"], ...
    [16;14;16;16;14;16],(.09:.02:.19)',.02*ones(6,1),[.2;.25;.27;.29;.8;.3],(.01:.01:.06)', ...
    'VariableNames',{'TaskLabel','NPeople','MeanDeltaCS','CI_Low','CI_High','HolmFWERP'});
writetable(T,fullfile(V,'PRIMARY_6p4s_50pct_COMPLETE_PRIMARY_RESULTS.csv'));
P.PaperDPI=90;P.GeneratePaperFigures=true;
music2_figures(files,results,C,raw,plv,spec,P,folder);
music2_slow_report(results,P,D,fullfile(folder,'FIGURES','MAIN'));
for j=1:8
    assert(isfile(fullfile(folder,'FIGURES','MAIN',sprintf('Fig%02d.pdf',j))));
end
p.update(1);
p.beginStage('Sensitivity analysis and ZIP tests',2,2);
music2_test_extra();music2_test_revision9(folder);p.update(1);
music2_test_zip();p.update(2);
p.finish();
fprintf('Music2 synthetic checks passed.\n');
end

function music2_test_slow(drawFigure)
% Deterministic synthetic tests. No EEG files required.
if nargin<1, drawFigure = false; end
stream = RandStream('mt19937ar','Seed',459103);
fs = 512;
w = round(6.4*fs);
starts = 1:round(w/2):4*w;
t = (0:starts(end)+w-2)/fs;
x = [sin(2*pi*10*t); sin(2*pi*19*t)] + .04*randn(stream,2,numel(t));
v = ones(numel(starts),2);
v(1,2) = NaN; v(2,1) = NaN; v(3,:) = NaN;
u = music2_slow_features(x,starts,w,fs,v);
assert(isequal(size(u),[numel(starts),4]));
assert(u(1,1)>u(1,2)+1 && u(2,2)>u(2,1)+1,'Band or channel mask mismatch.');
assert(all(isnan(u(3,:))) && all(isfinite(u(4:end,:)),'all'));
% A common amplitude multiplier should add 2*log10(gain) to log power
% and leave both log-log slopes unchanged.
b = music2_slow_features(10*x,starts,w,fs,v);
err = b-u-[2 2 0 0];
assert(max(abs(err(isfinite(err))))<1e-7,'Slow-feature scaling check failed.');
% Unmatched or constant entries must not contribute to either paired mean.
results = cell(6,1);
q = 0;
for person = 1:2
    for task = 0:2
        q = q+1;
        a = struct('Dyad',1,'Musician',person,'Task',task,'WindowSeconds',6.4, ...
            'Overlap',.5,'File',string(sprintf('test_%d_%d',person,task)), ...
            'Delta',randn(stream,24,5),'Slow',randn(stream,24,4,5));
        a.Slow(:,1,:) = reshape(a.Delta,24,1,5);
        if task==1 && person==1
            a.Slow(1,1,1) = NaN;
        elseif task==1 && person==2
            a.Slow(:,1,1) = 0;
        end
        results{q} = {[],a};
    end
end
P = struct('WindowSeconds',6.4,'Overlap',.5,'RobustMinSamples',8, ...
    'PaperDPI',85,'GeneratePaperFigures',drawFigure);
tmp = tempname;
mkdir(tmp);
clean = onCleanup(@() rmdir(tmp,'s')); %#ok<NASGU>
music2_slow_report(results,P,tmp);
out = fullfile(tmp,'SLOW_COMPARATORS');
R = readtable(fullfile(out,'SLOW_RECORDING_EDGES.csv'),'TextType','string');
j = R.Feature=="AlphaLogPower" & R.Task==1 & R.Edge=="T-F" & R.Musician==1;
assert(nnz(j)==1 && R.MatchedWindows(j)==23);
d = results{2}{2}.Delta(2:end,1:2);
ref = corr(d(:,1),d(:,2),'Type','Spearman');
assert(abs(ref-R.MatchedCS(j))<1e-10,'CS was not recomputed on the feature mask.');
C = readtable(fullfile(out,'SLOW_EDGE_TASK_MEANS.csv'),'TextType','string');
j = C.Feature=="AlphaLogPower" & C.Task==1 & C.Edge=="T-F";
assert(nnz(j)==1 && C.NMusicians(j)==1,'A constant feature retained an unmatched musician.');
S = readtable(fullfile(out,'SLOW_EFFECT_PATTERN.csv'),'TextType','string');
j = S.Feature=="AlphaLogPower";
assert(S.NMatchedCells(j)==20 && abs(S.Spearman(j)-1)<1e-10, ...
    'Identical trajectories should yield identical effect patterns.');
assert(S.NMatchedCells(S.Feature=="PowerAdjustedCS")==0, ...
    'A perfectly explained trajectory must have undefined partial correlation.');
if drawFigure, assert(isfile(fullfile(out,'SLOW_COMPARATORS.pdf'))); end
end

function music2_test_window_diagnostics()
% Small deterministic test. Generate no study results and leave no files.
P = struct('WindowSeconds',6.4,'Overlap',.5,'StripeWidth',.18, ...
    'ST',.2,'EN',.8,'Rule',1,'IAAFTReplicates',3, ...
    'IAAFTMaxIterations',5,'IAAFTSeed',915723);
fs = 512;
nw = round(P.WindowSeconds*fs);
starts = 1+(0:3)*round(nw*(1-P.Overlap));
s = RandStream('mt19937ar','Seed',31291);
X = filter(1,[1 -.85],randn(s,2,starts(end)+nw-1),[],2);
X(2,1) = NaN;
X(2,starts(end):end) = 0;
d = nan(4,2);
r = nan(4,2);
e = zeros(4,2);
for c = 1:2
    for w = 1:4
        x = X(c,starts(w):starts(w)+nw-1);
        if any(~isfinite(x)) || max(x)==min(x), continue; end
        [d(w,c),info] = MDEAcorrected(x,P.StripeWidth,P.Rule,P.ST,P.EN,0);
        r(w,c) = info.R2;
        e(w,c) = info.NumEvents;
        assert(e(w,c)==nnz(diff(floor(info.NormalizedData/P.StripeWidth))), ...
            'Transition counts must exclude the diffusion initialization.');
        assert(isequal(find(info.FitMask(:))',(8:31)), 'Unexpected primary lag indices.');
    end
end
args = {X,["FT7","FT8"],starts,nw,fs,d,r,e};
tail = {1,'demo.set',0,1};
T = music2_window_diagnostics(args{:},P,tail{:});
U = music2_window_diagnostics(args{:},P,tail{:});
assert(isequaln(T,U) && height(T)==8,'Unexpected IAAFT or window reproducibility.');
ok = T.ValidInput;
assert(nnz(ok)==6 && all(isnan(T.Transitions(~ok))) && all(T.NFiniteIAAFT(ok)==3));
assert(all(T.NWithinTolerance(ok)+T.NFixedAboveTolerance(ok)+T.NAtLimitAboveTolerance(ok)==3));
assert(all(T.MaxSpectrumError(ok)>=0 & T.MaxSpectrumError(ok)<1));
out = tempname;
mkdir(out);
cleanup = onCleanup(@()rmdir(out,'s')); %#ok<NASGU>
U.File(:) = "demo2.set";
music2_write_window_diagnostics({{T,[],[],[],[]},[],U},P,out);
D = fullfile(out,'MDEA_WINDOW_DIAGNOSTICS');
A = readtable(fullfile(D,'CHANNEL_WINDOWS.csv'));
S = readtable(fullfile(D,'SERIES_SPREAD.csv'));
G = readtable(fullfile(D,'LAG_GRID.csv'));
assert(height(A)==16 && height(S)==6 && height(G)==39);
W = readtable(fullfile(D,'WINDOW_SUMMARY.csv'));
assert(abs(W.MedianObservedDelta(1)-median(A.ObservedDelta,'omitnan'))<1e-10, ...
    'The primary median must pool individual channel windows.');
assert(G.LagSamples(8)==4 && G.LagSamples(31)==284);
assert(all(S.NMatched(string(S.Level)=="ROI")==4));
v = mean(var(T.IAAFTDelta(1:4,:),0,2))/var(d(:,1));
j = find(string(S.Series)=="FT7",1);
assert(abs(S.WithinVarianceRatio(j)-v)<1e-8*max(1,v));
P.IAAFTReplicates = 0;
U = music2_window_diagnostics(args{:},P,tail{:});
assert(all(U.NFiniteIAAFT==0) && isequaln(U.Transitions,T.Transitions));
music2_write_window_diagnostics({U},P,out);
S = readtable(fullfile(D,'SERIES_SPREAD.csv'));
assert(all(S.NMatched==0));
end

function music2_test_task_inference()
% Synthetic regression check, independent of EEG inputs and graphics.
prior = rng;
restore = onCleanup(@()rng(prior)); %#ok<NASGU>
V = tempname;
mkdir(V);
discard = onCleanup(@()rmdir(V,'s')); %#ok<NASGU>
names = {'Coordination','Call-and-response','Familiar','Unfamiliar','Improvisation','Listening'};
edges = ["T-F";"T-C";"T-P";"T-O";"F-C";"F-P";"F-O";"C-P";"C-O";"P-O"];
[p,t,e] = ndgrid(1:10,1:6,1:10);
p = p(:); t = t(:); e = e(:);
d = p/128+t/32+e/64;
d(p==3 & t==3 & e==10) = NaN; % Unequal edge coverage in an observed task.
a = table(compose("P%02d",p),t,edges(e),d, ...
    'VariableNames',{'PersonID','Task','Edge','DeltaCS'});
a((p==1 & t==2) | (p==2 & t==5),:) = [];
rng(260924,'twister');
[T,E,people] = music2_task_inference(a,V,names);
after = rng;
assert(isequal(T.NPeople,[10;9;10;10;9;10]) && people(3)=="P03");
assert(T.MinEdges(3)==9 && T.MedianEdges(3)==10 && T.NComplete10(3)==9);
assert(abs(E(3,3)-(3/128+3/32+5/64))<1e-12);
assert(all(T.CI_Low<T.MeanDeltaCS & T.MeanDeltaCS<T.CI_High));
assert(all(T.CIMethod=="BCa"));
S = readtable(fullfile(V,'PRIMARY_TEN_EDGE_SENSITIVITY.csv'));
assert(S.CompleteMinusAvailable(3)>0 && S.CompleteMinusAvailable(1)==0);

% Recreate the old bootstrap, including the next RNG state. Verify the BCa
% formula independently with explicit leave-one-out means for a skewed task.
rng(260924,'twister');
for j=1:6
    x = E(isfinite(E(:,j)),j);
    m = numel(x);
    b = zeros(5000,1);
    for h=1:5000
        b(h) = mean(x(randi(m,m,1)));
    end
    pct = prctile(b,[2.5 97.5]);
    assert(abs(T.Percentile_Low(j)-pct(1))<1e-12 && abs(T.Percentile_High(j)-pct(2))<1e-12);
    if j==3
        jack = zeros(m,1);
        for i=1:m, jack(i)=mean(x((1:m)~=i)); end
        v = mean(jack)-jack;
        acc = sum(v.^3)/(6*sum(v.^2)^1.5);
        assert(abs(T.Acceleration(j)-acc)<1e-12);
        tol = 32*eps(max(1,norm(x,Inf)));
        offset = b-mean(x);
        z0 = norminv(mean(double(offset < -tol)+.5*double(abs(offset)<=tol)));
        w = z0+norminv([.025 .975]);
        bounds = prctile(b,100*normcdf(z0+w./(1-acc*w)));
        assert(max(abs([T.CI_Low(j),T.CI_High(j)]-bounds))<1e-10);
    end
end
current = rng;
assert(isequal(after,current),'Bootstrap changed the expected primary random stream.');
assert(height(T)==6 && isequal(T.Task,(1:6)') && isequal(T.TaskLabel,string(names(:))));
assert(height(S)==6 && isequal(S.NPeople,T.NPeople));

% Check constant effects and a condition with too few observed musicians.
a.DeltaCS(:) = 0.1;
a(a.Task==2 & ismember(a.PersonID,["P02","P03"]),:) = [];
rng(260924,'twister');
T = music2_task_inference(a,V,names);
assert(T.NPeople(2)==7 && T.CIMethod(2)=="N below 8");
assert(isnan(T.CI_Low(2)) && T.CIMethod(1)=="Degenerate");
end

%% Optional reliability analysis for two scaling series

function R = CS_reliability_test_scaling_series_Strength(X, Y, PLOT, varargin)
% Korosh Mahmoodi
% CS reliability test for two local scaling-exponent time series X and Y.
%
% PURPOSE
%   Given two scaling time series, e.g. MDEA delta_X(t) and delta_Y(t),
%   test whether their Complexity Synchronization (CS = correlation) is
%   reliable after accounting for overlap-induced autocorrelation.
%
% MAIN OUTPUTS
%   R.CS                 observed Pearson correlation between X and Y
%   R.N                  number of delta points
%   R.ac1_X, R.ac1_Y     lag-1 autocorrelation of X and Y
%   R.tau_X, R.tau_Y     integrated autocorrelation time estimates
%   R.Neff_lag1          effective N using lag-1 correction
%   R.Neff_int           effective N using integrated autocorrelation time
%   R.p_naive            ordinary p-value assuming independent samples
%   R.p_eff_lag1         p-value using lag-1 effective N
%   R.p_eff_int          p-value using integrated-autocorrelation effective N
%   R.p_circshift        surrogate p-value from circular shifts
%   R.p_phase            surrogate p-value from phase-randomized surrogates
%   R.CI_block           moving block bootstrap CI for CS
%   R.reliable           final YES/NO decision
%   R.reasons            reasons for the decision
%
% USAGE
%   R = Music2('reliability', deltaX, deltaY, 1);  % plot
%   R = Music2('reliability', deltaX, deltaY, 0);  % no plot
%

% PLOT input
%   PLOT = 1 creates diagnostic plots.
%   PLOT = 0 suppresses diagnostic plots.
%   If omitted or empty, PLOT defaults to 1.
% OPTIONAL NAME-VALUE PARAMETERS
%   'Alpha'        default 0.05     significance level
%   'NSurr'        default 2000     number of surrogates
%   'NBoot'        default 2000     number of block bootstrap samples
%   'MinNeff'      default 20       minimum acceptable effective sample size
%   'BlockLength'  default []       if empty, estimated from autocorrelation
%   'MaxLag'       default []       if empty, floor(N/4)
%   'Verbose'      default PLOT     print summary only when PLOT = 1
%   'Strength'     default 5        reliability level from 1 to 5
%   'ReliabilityStrength' []         alias for Strength
%
% NOTES
%   This code does NOT need Statistics Toolbox.
%   It is intended for short scaling series, N ~ 100 to 200.

%% ---------------- Parse inputs ----------------
if nargin < 3 || isempty(PLOT)
    PLOT = 1;
end
PLOT = logical(PLOT);

p = inputParser;
p.addParameter('Alpha', 0.05, @(z) isnumeric(z) && isscalar(z));
p.addParameter('NSurr', 2000, @(z) isnumeric(z) && isscalar(z));
p.addParameter('NBoot', 2000, @(z) isnumeric(z) && isscalar(z));
p.addParameter('MinNeff', 20, @(z) isnumeric(z) && isscalar(z));
p.addParameter('BlockLength', [], @(z) isempty(z) || (isnumeric(z) && isscalar(z)));
p.addParameter('MaxLag', [], @(z) isempty(z) || (isnumeric(z) && isscalar(z)));
p.addParameter('Verbose', PLOT, @(z) islogical(z) || isnumeric(z));
p.addParameter('Strength', 5, @(z) isnumeric(z) && isscalar(z));
p.addParameter('ReliabilityStrength', [], @(z) isempty(z) || (isnumeric(z) && isscalar(z)));
p.parse(varargin{:});
opt = p.Results;

% ReliabilityStrength is accepted as an alias so older code can call:
%   'ReliabilityStrength', Strength
if ~isempty(opt.ReliabilityStrength)
    opt.Strength = opt.ReliabilityStrength;
end
opt.Strength = round(opt.Strength);
opt.Strength = max(1, min(5, opt.Strength));

StrengthNames = {'Exploratory','Weak','Moderate','Strong','VeryStrict'};
StrengthName = StrengthNames{opt.Strength};

% If PLOT = 0, suppress all command-window output too.
% This overrides any 'Verbose' value passed in varargin.
if ~PLOT
    opt.Verbose = false;
end

X = X(:);
Y = Y(:);
ok = isfinite(X) & isfinite(Y);
X = X(ok);
Y = Y(ok);

N = numel(X);
if N < 10
    error('Too few valid points. Need at least about 10 delta points.');
end

% Demeaned versions for autocorrelation/surrogates
X0 = X - mean(X);
Y0 = Y - mean(Y);

if std(X0) == 0 || std(Y0) == 0
    error('One of the scaling time series has zero variance. CS is undefined.');
end

if isempty(opt.MaxLag)
    maxLag = max(1, floor(N/4));
else
    maxLag = min(opt.MaxLag, N-2);
end

%% ---------------- Observed CS and ordinary p-value ----------------
CS = localCorr(X, Y);
p_naive = localCorrP_fromN(CS, N);

%% ---------------- Autocorrelation and effective sample size ----------------
ac1_X = localLagCorr(X, 1);
ac1_Y = localLagCorr(Y, 1);

% Conservative lag-1 correction for correlation between two autocorrelated series
prod_ac = ac1_X * ac1_Y;
Neff_lag1 = N * (1 - prod_ac) / max(eps, (1 + prod_ac));
Neff_lag1 = max(3, min(N, Neff_lag1));
p_eff_lag1 = localCorrP_fromN(CS, Neff_lag1);

% Integrated autocorrelation time correction
[acf_X, tau_X] = localIntegratedAutocorr(X, maxLag);
[acf_Y, tau_Y] = localIntegratedAutocorr(Y, maxLag);
% For cross-correlation, use the larger tau as a conservative correction.
tau_pair = max([tau_X, tau_Y, 1]);
Neff_int = N / tau_pair;
Neff_int = max(3, min(N, Neff_int));
p_eff_int = localCorrP_fromN(CS, Neff_int);

%% ---------------- Choose block length ----------------
if isempty(opt.BlockLength)
    blockLength = max(3, ceil(2 * tau_pair));
    blockLength = min(blockLength, max(3, floor(N/3)));
else
    blockLength = max(2, round(opt.BlockLength));
    blockLength = min(blockLength, max(2, floor(N/2)));
end

%% ---------------- Circular-shift surrogates ----------------
% Preserves each time series exactly, including autocorrelation, but destroys
% zero-lag alignment by random circular shifts.
CS_circ = nan(opt.NSurr,1);
for b = 1:opt.NSurr
    shift = randi([1, N-1]);
    Ys = circshift(Y, shift);
    CS_circ(b) = localCorr(X, Ys);
end
p_circ = (1 + sum(abs(CS_circ) >= abs(CS))) / (opt.NSurr + 1);

%% ---------------- Phase-randomized surrogates ----------------
% Preserves approximate power spectrum/autocorrelation and destroys coupling.
CS_phase = nan(opt.NSurr,1);
for b = 1:opt.NSurr
    Xs = localPhaseRandomize(X0) + mean(X);
    Ys = localPhaseRandomize(Y0) + mean(Y);
    CS_phase(b) = localCorr(Xs, Ys);
end
p_phase = (1 + sum(abs(CS_phase) >= abs(CS))) / (opt.NSurr + 1);

%% ---------------- Moving block bootstrap confidence interval ----------------
CS_boot = nan(opt.NBoot,1);
for b = 1:opt.NBoot
    idx = localCircularBlockIndices(N, blockLength);
    CS_boot(b) = localCorr(X(idx), Y(idx));
end
CI_block = localPercentile(CS_boot, [2.5 97.5]);

%% ---------------- Decision rules with 5 reliability strengths ----------------
% The individual tests are:
%   passNeff  : enough effective samples after integrated autocorrelation correction
%   passP     : corrected p-value based on integrated-autocorrelation Neff
%   passCirc  : circular-shift surrogate test, preserving each series and overlap structure
%   passPhase : phase-randomized surrogate test, preserving approximate spectrum/autocorrelation
%   passCI    : moving-block bootstrap confidence interval does not include zero
%   passAbsCS : exploratory effect-size screen, |CS| >= 0.25
%
% ReliabilityStrength / Strength levels:
%   1 = Exploratory : |CS| >= 0.25 OR corrected p-value passes
%   2 = Weak        : Neff passes AND (corrected p-value OR bootstrap CI passes)
%   3 = Moderate    : Neff passes AND corrected p-value passes AND
%                     (circular-shift surrogate OR bootstrap CI passes)
%   4 = Strong      : Neff passes AND corrected p-value passes AND
%                     circular-shift surrogate passes AND bootstrap CI passes
%   5 = VeryStrict  : Neff passes AND corrected p-value passes AND
%                     circular-shift surrogate passes AND phase surrogate passes AND
%                     bootstrap CI passes

reasons = {};

passNeff  = Neff_int >= opt.MinNeff;
passP     = p_eff_int < opt.Alpha;
passCirc  = p_circ < opt.Alpha;
passPhase = p_phase < opt.Alpha;
passCI    = ~(CI_block(1) <= 0 && CI_block(2) >= 0);
passAbsCS = abs(CS) >= 0.25;

switch opt.Strength
    case 1
        reliable = passAbsCS || passP;
        ruleText = 'Strength 1 Exploratory: |CS| >= 0.25 OR corrected p-value passes.';

    case 2
        reliable = passNeff && (passP || passCI);
        ruleText = 'Strength 2 Weak: Neff passes AND (corrected p-value OR bootstrap CI passes).';

    case 3
        reliable = passNeff && passP && (passCirc || passCI);
        ruleText = 'Strength 3 Moderate: Neff passes AND corrected p-value passes AND (circular-shift surrogate OR bootstrap CI passes).';

    case 4
        reliable = passNeff && passP && passCirc && passCI;
        ruleText = 'Strength 4 Strong: Neff passes AND corrected p-value passes AND circular-shift surrogate passes AND bootstrap CI passes.';

    case 5
        reliable = passNeff && passP && passCirc && passPhase && passCI;
        ruleText = 'Strength 5 VeryStrict: Neff passes AND corrected p-value passes AND circular-shift surrogate passes AND phase surrogate passes AND bootstrap CI passes.';
end

reasons{end+1} = sprintf('Reliability level = %d (%s). %s', opt.Strength, StrengthName, ruleText);

if passNeff
    reasons{end+1} = sprintf('PASS: integrated-autocorrelation effective N = %.1f >= %.1f.', Neff_int, opt.MinNeff);
else
    reasons{end+1} = sprintf('FAIL: integrated-autocorrelation effective N = %.1f < %.1f.', Neff_int, opt.MinNeff);
end

if passP
    reasons{end+1} = sprintf('PASS: corrected p-value = %.4g < %.3g.', p_eff_int, opt.Alpha);
else
    reasons{end+1} = sprintf('FAIL: corrected p-value = %.4g >= %.3g.', p_eff_int, opt.Alpha);
end

if passCirc
    reasons{end+1} = sprintf('PASS: circular-shift surrogate p = %.4g < %.3g.', p_circ, opt.Alpha);
else
    reasons{end+1} = sprintf('FAIL: circular-shift surrogate p = %.4g >= %.3g.', p_circ, opt.Alpha);
end

if passPhase
    reasons{end+1} = sprintf('PASS: phase-randomized surrogate p = %.4g < %.3g.', p_phase, opt.Alpha);
else
    reasons{end+1} = sprintf('FAIL: phase-randomized surrogate p = %.4g >= %.3g.', p_phase, opt.Alpha);
end

if passCI
    reasons{end+1} = sprintf('PASS: block-bootstrap CI does not include zero: [%.3f, %.3f].', CI_block(1), CI_block(2));
else
    reasons{end+1} = sprintf('FAIL: block-bootstrap CI includes zero: [%.3f, %.3f].', CI_block(1), CI_block(2));
end

if passAbsCS
    reasons{end+1} = sprintf('PASS: exploratory effect-size screen |CS| = %.3f >= 0.25.', abs(CS));
else
    reasons{end+1} = sprintf('FAIL: exploratory effect-size screen |CS| = %.3f < 0.25.', abs(CS));
end

%% ---------------- Store output ----------------
R = struct;
R.CS = CS;
R.N = N;
R.ac1_X = ac1_X;
R.ac1_Y = ac1_Y;
R.acf_X = acf_X;
R.acf_Y = acf_Y;
R.tau_X = tau_X;
R.tau_Y = tau_Y;
R.tau_pair = tau_pair;
R.Neff_lag1 = Neff_lag1;
R.Neff_int = Neff_int;
R.p_naive = p_naive;
R.p_eff_lag1 = p_eff_lag1;
R.p_eff_int = p_eff_int;
R.NSurr = opt.NSurr;
R.NBoot = opt.NBoot;
R.CS_circ = CS_circ;
R.CS_phase = CS_phase;
R.p_circshift = p_circ;
R.p_phase = p_phase;
R.blockLength = blockLength;
R.CS_boot = CS_boot;
R.CI_block = CI_block;
R.alpha = opt.Alpha;
R.MinNeff = opt.MinNeff;
R.Strength = opt.Strength;
R.ReliabilityStrength = opt.Strength;
R.StrengthName = StrengthName;
R.passNeff = passNeff;
R.passP = passP;
R.passCirc = passCirc;
R.passPhase = passPhase;
R.passCI = passCI;
R.passAbsCS = passAbsCS;
R.reliable = reliable;
R.reasons = reasons;

%% ---------------- Print summary ----------------
if opt.Verbose
    fprintf('\n============================================================\n');
    fprintf('CS RELIABILITY TEST FOR TWO SCALING TIME SERIES\n');
    fprintf('============================================================\n');
    fprintf('N delta points                 : %d\n', N);
    fprintf('Reliability strength           : %d (%s)\n', opt.Strength, StrengthName);
    fprintf('Observed CS                    : %.4f\n', CS);
    fprintf('Lag-1 AC X, Y                  : %.4f, %.4f\n', ac1_X, ac1_Y);
    fprintf('Integrated tau X, Y            : %.2f, %.2f\n', tau_X, tau_Y);
    fprintf('Effective N, lag-1 correction  : %.2f\n', Neff_lag1);
    fprintf('Effective N, integrated AC     : %.2f\n', Neff_int);
    fprintf('p naive                        : %.4g\n', p_naive);
    fprintf('p effective lag-1              : %.4g\n', p_eff_lag1);
    fprintf('p effective integrated AC      : %.4g\n', p_eff_int);
    fprintf('p circular-shift surrogate     : %.4g\n', p_circ);
    fprintf('p phase-randomized surrogate   : %.4g\n', p_phase);
    fprintf('Block length used              : %d\n', blockLength);
    fprintf('Block-bootstrap 95%% CI         : [%.4f, %.4f]\n', CI_block(1), CI_block(2));
    fprintf('------------------------------------------------------------\n');
    if reliable
        fprintf('FINAL DECISION: RELIABLE CS\n');
    else
        fprintf('FINAL DECISION: NOT RELIABLE / USE CAUTION\n');
    end
    fprintf('------------------------------------------------------------\n');
    for i = 1:numel(reasons)
        fprintf('%s\n', reasons{i});
    end
    fprintf('============================================================\n\n');
end

%% ---------------- Plot diagnostics ----------------
if PLOT
    figure('Color','w','Position',[100 100 1200 720]);
    tiledlayout(2,3,'Padding','compact','TileSpacing','compact');

    nexttile; hold on; box on;
    plot(X,'-','LineWidth',1.3);
    plot(Y,'-','LineWidth',1.3);
    xlabel('Window index'); ylabel('\delta(t)');
    title(sprintf('Scaling series, CS = %.3f', CS));
    legend('X','Y','Location','best'); grid on;

    nexttile; hold on; box on;
    lags = 0:numel(acf_X)-1;
    plot(lags, acf_X, '-o', 'LineWidth',1.2);
    plot(lags, acf_Y, '-o', 'LineWidth',1.2);
    xlabel('Lag'); ylabel('Autocorrelation');
    title(sprintf('ACF: N_{eff}=%.1f', Neff_int));
    legend('X','Y','Location','best'); grid on;

    nexttile; hold on; box on;
    histogram(CS_circ, 40, 'Normalization','pdf');
    xline(CS, 'r', 'LineWidth',2);
    xline(-CS, 'r--', 'LineWidth',1.5);
    xlabel('Surrogate CS'); ylabel('Density');
    title(sprintf('Circular-shift null, p=%.3g', p_circ)); grid on;

    nexttile; hold on; box on;
    histogram(CS_phase, 40, 'Normalization','pdf');
    xline(CS, 'r', 'LineWidth',2);
    xline(-CS, 'r--', 'LineWidth',1.5);
    xlabel('Surrogate CS'); ylabel('Density');
    title(sprintf('Phase-randomized null, p=%.3g', p_phase)); grid on;

    nexttile; hold on; box on;
    histogram(CS_boot, 40, 'Normalization','pdf');
    xline(CS, 'r', 'LineWidth',2);
    xline(CI_block(1), 'k--', 'LineWidth',1.5);
    xline(CI_block(2), 'k--', 'LineWidth',1.5);
    xlabel('Bootstrap CS'); ylabel('Density');
    title(sprintf('Block bootstrap CI [%.2f, %.2f]', CI_block(1), CI_block(2))); grid on;

    nexttile; axis off;
    if reliable
        decisionText = 'FINAL: RELIABLE CS';
    else
        decisionText = 'FINAL: NOT RELIABLE / CAUTION';
    end
    txt = sprintf(['%s\n\n' ...
        'Strength = %d (%s)\nN = %d\nCS = %.3f\nN_eff = %.1f\n' ...
        'p_eff = %.3g\np_circ = %.3g\np_phase = %.3g\n' ...
        'CI = [%.3f, %.3f]\n\n%s'], ...
        decisionText, opt.Strength, StrengthName, N, CS, Neff_int, p_eff_int, p_circ, p_phase, ...
        CI_block(1), CI_block(2), strjoin(reasons, '\n'));
    text(0.02,0.98,txt,'Units','normalized','VerticalAlignment','top', ...
        'FontName','Arial','FontSize',11,'Interpreter','none');
end

end

%% ========================================================================
% LOCAL FUNCTIONS
% ========================================================================
function r = localCorr(x,y)
    x = x(:); y = y(:);
    ok = isfinite(x) & isfinite(y);
    x = x(ok); y = y(ok);
    if numel(x) < 3 || std(x)==0 || std(y)==0
        r = NaN; return;
    end
    x = x - mean(x);
    y = y - mean(y);
    r = sum(x.*y) / sqrt(sum(x.^2)*sum(y.^2));
end

function p = localCorrP_fromN(r, nEff)
    if ~isfinite(r) || ~isfinite(nEff) || nEff < 3
        p = NaN; return;
    end
    nEff = max(3, nEff);
    df = nEff - 2;
    if abs(r) >= 1
        p = 0;
    else
        tval = abs(r) * sqrt(df / max(eps, 1-r^2));
        % Two-tailed p-value for t distribution using betainc.
        p = betainc(df/(df + tval^2), df/2, 0.5);
    end
end

function ac = localLagCorr(x, lag)
    x = x(:);
    if numel(x) <= lag+2
        ac = NaN; return;
    end
    ac = localCorr(x(1:end-lag), x(1+lag:end));
end

function [acf, tau] = localIntegratedAutocorr(x, maxLag)
    x = x(:);
    x = x(isfinite(x));
    N = numel(x);
    maxLag = min(maxLag, N-2);
    acf = nan(maxLag+1,1);
    acf(1) = 1;
    for k = 1:maxLag
        acf(k+1) = localLagCorr(x,k);
    end

    % Initial positive sequence: sum until autocorrelation becomes <= 0.
    s = 0;
    for k = 1:maxLag
        if ~isfinite(acf(k+1)) || acf(k+1) <= 0
            break;
        end
        s = s + acf(k+1);
    end
    tau = 1 + 2*s;
    tau = max(1, tau);
end

function xs = localPhaseRandomize(x)
    x = x(:);
    N = numel(x);
    Xf = fft(x);
    Yf = Xf;

    if mod(N,2)==0
        pos = 2:(N/2);
        nyq = N/2 + 1;
        phases = 2*pi*rand(numel(pos),1);
        Yf(pos) = abs(Xf(pos)) .* exp(1i*phases);
        Yf(N-pos+2) = conj(Yf(pos));
        Yf(nyq) = Xf(nyq); % Nyquist unchanged
    else
        pos = 2:((N+1)/2);
        phases = 2*pi*rand(numel(pos),1);
        Yf(pos) = abs(Xf(pos)) .* exp(1i*phases);
        Yf(N-pos+2) = conj(Yf(pos));
    end
    Yf(1) = Xf(1); % mean component unchanged
    xs = real(ifft(Yf));
end

function idx = localCircularBlockIndices(N, blockLength)
    idx = zeros(N,1);
    pos = 1;
    while pos <= N
        startIdx = randi(N);
        block = mod((startIdx:startIdx+blockLength-1)-1, N) + 1;
        take = min(blockLength, N-pos+1);
        idx(pos:pos+take-1) = block(1:take);
        pos = pos + take;
    end
end

function q = localPercentile(x, pct)
    x = sort(x(isfinite(x)));
    if isempty(x)
        q = [NaN NaN]; return;
    end
    q = nan(size(pct));
    N = numel(x);
    for i = 1:numel(pct)
        pos = 1 + (N-1) * pct(i)/100;
        lo = floor(pos); hi = ceil(pos);
        if lo == hi
            q(i) = x(lo);
        else
            q(i) = x(lo) + (pos-lo)*(x(hi)-x(lo));
        end
    end
end

%% Ninth revision. Tables and exploratory checks against Rest

function [folder,archive]=music2_tables_only(source)
% Use private, full-precision channel and edge CSVs from one run. No EEG,
% figure files, old .mat checkpoints or executable input files are loaded.
assert((ischar(source) || (isstring(source) && isscalar(source))) && isfolder(source), ...
    'Pass the extracted run folder containing FULL_COHORT_ROBUSTNESS.');
[ok,info]=fileattrib(char(source));
assert(ok && isscalar(info) && info.directory,'Select exactly one completed run folder.');
source=info.Name;
csv=fullfile(source,'FULL_COHORT_ROBUSTNESS','MDEA_WINDOW_DIAGNOSTICS','CHANNEL_WINDOWS.csv');
assert(isfile(csv),'Missing CHANNEL_WINDOWS.csv. Select the run root, not the Overleaf project.');
P=music2_parameters(Music2_settings(),false);
opt=detectImportOptions(csv,'Delimiter',',','VariableNamingRule','preserve');
assert(nnz(startsWith(opt.VariableNames,'IAAFTDelta_'))==8, ...
    'Table S1 of the ninth revision needs eight IAAFT replicates per channel-window.');
P.IAAFTReplicates=8;
folder=fullfile(fileparts(source),['Music2_tables_' datestr(now,'yyyymmdd_HHMMSS_FFF')]);
assert(~isfolder(folder),'Output folder already exists. Try again.');
mkdir(folder);
bar=music2_progress(10);
clean=onCleanup(bar.dispose); %#ok<NASGU>
bar.beginStage('Rebuilding manuscript tables from saved windows',7,7);
music2_extra_checks(source,P,bar,folder,folder);
bar.beginStage('Compressing and verifying tables',3,3);
archive=music2_zip_results(folder,bar);
bar.finish();
fprintf('Tables and numerical checks   %s\nVerified results ZIP   %s\n',folder,archive);
end

function [rho,early,late,k]=music2_rate_halves(d,r,starts,width,minN)
% d and r have two columns in chronological window order. The two nuisance
% regressors are the two regional rates, without power or cross-recording fits.
rho=NaN;early=NaN;late=NaN;
n=size(d,1); k=floor((n-1)/2);
assert(isequal(size(d),size(r),[n 2]) && numel(starts)==n && all(diff(starts)>0), ...
    'Invalid window order or mismatched regional trajectories.');
if k>=minN
    assert(starts(k)+width-1 < starts(n-k+1), ...
        'The early and late windows would share EEG samples.');
    % Split before filtering: a missing estimate cannot shift the boundary.
    ix=[(1:k)' (n-k+1:n)'];
    v=nan(1,2);
    for j=1:2
        z=d(ix(:,j),:);
        z=z(all(isfinite(z),2),:);
        if size(z,1)>=minN,v(j)=music2_sweep_spearman(z(:,1),z(:,2));end
    end
    early=v(1);late=v(2);
end
z=[d r]; z=z(all(isfinite(z),2),:);
if size(z,1)<minN,return;end
z=tiedrank(z);
B=[ones(size(z,1),1),z(:,3:4)];
if rank(B)<3,return;end
u=z(:,1:2)-B*(B\z(:,1:2));
if any(vecnorm(u)<=1e-10*vecnorm(z(:,1:2))),return;end
rho=slowRho(u);
end

function [L,rate,counts]=music2_matched_levels(E,H,T,slow,QC)
% Pair the same edge and musician before averaging. Use the full signed CS,
% never its magnitude. All three views use identical support in this study.
assert(isequal(size(H),[height(E) 4]) && all(isfinite(H(:))), ...
    'Incomplete rate or half-recording estimates. Check the primary window support.');
assert(all(E.NWindows==E.PairedWindows) && all(H(:,4)==floor((E.NWindows-1)/2)), ...
    'Missing primary windows or an invalid within-recording split.');
key=E.PersonID+"|"+E.Edge;
assert(numel(unique(key+"|"+string(E.Task)))==height(E),'Duplicate musician/task/edge.');
base=find(E.Task==0);
a=find(E.Task>0);
[paired,idx]=ismember(key(a),key(base));
assert(all(paired),'Missing Rest edge for an observed task edge.');
b=base(idx);
values=[E.SignedCS H(:,1:3)];
A=E(a,{'Task','PersonID','Edge'});
rate=music2_extra_family(A,values(a,2)-values(b,2),"Regional crossing rates",T.TaskLabel,0);
L=table(T.Task,T.TaskLabel,T.NPeople,'VariableNames',{'Task','Condition','N'});
metrics=["Original","RateAdjusted","Early","Late"];
for j=1:numel(metrics)
    q=nan(6,3);
    for t=1:6
        rows=E.Task(a)==t;
        [~,~,id]=unique(E.PersonID(a(rows)));
        rest=accumarray(id,values(b(rows),j),[],@mean);
        task=accumarray(id,values(a(rows),j),[],@mean);
        assert(numel(rest)==T.NPeople(t) && numel(rest)>0,'Unmatched participants in task %d.',t);
        q(t,:)=[mean(rest),mean(task),mean(task-rest)];
    end
    L.(char(metrics(j)+"Rest"))=q(:,1);
    L.(char(metrics(j)+"Task"))=q(:,2);
    L.(char(metrics(j)+"Change"))=q(:,3);
end
assert(all(abs(L.OriginalChange-T.MeanDeltaCS)<1e-8) && ...
    all(abs(L.RateAdjustedChange-rate.MeanDeltaCS)<1e-10),'Inconsistent musician-level means.');
d=sortrows(slow(slow.Feature=="DFA1",:),'Task');
assert(isequal(d.Task,T.Task) && isequal(d.NMusicians,T.NPeople),'Unmatched DFA1 estimates.');
L.DFA1CorrelationChange=d.MeanDeltaComparator;
% Unweighted Rest across people differs from averaging the six matched Rest means.
[~,~,id]=unique(E.PersonID(base));
counts=struct;
counts.RestEarly=mean(accumarray(id,values(base,3),[],@mean));
counts.RestLate=mean(accumarray(id,values(base,4),[],@mean));
counts.NRest=max(id);
counts.NPairedEdges=numel(a);
counts.NSixEdges=nnz(accumarray(findgroups(A.PersonID,A.Task),1)==6);
counts.NTenEdges=nnz(accumarray(findgroups(A.PersonID,A.Task),1)==10);
[files,first]=unique(E.File);
[ok,map]=ismember(files,QC.File);
assert(all(ok) && numel(files)==height(QC) && numel(unique(QC.File))==height(QC), ...
    'Every recording requires a single Temporal coverage row.');
channels=QC.NChannels(map);
assert(all(isfinite(channels) & channels>=0),'Missing Temporal channel counts.');
id=findgroups(E.PersonID(first));
counts.Recordings=numel(files);
counts.TemporalZero=nnz(channels==0);
counts.TemporalOne=nnz(channels==1);
counts.TemporalEligible=nnz(channels>=2);
counts.MusiciansChangingTemporalCount=nnz(accumarray(id,channels,[],@max)~=accumarray(id,channels,[],@min));
end

function music2_extra_checks(OUT,P,progress,V,Q)
% The same seven steps are run for fresh EEG and for the saved-window path.
D=fullfile(OUT,'FULL_COHORT_ROBUSTNESS');
src=fullfile(OUT,'UNIFIED_PUBLICATION','STATISTICAL_VALIDATION');
if ~isfolder(Q),mkdir(Q);end
T=music2_extra_read(fullfile(src,'PRIMARY_6p4s_50pct_COMPLETE_PRIMARY_RESULTS.csv'), ...
    "TaskLabel",["Task","NPeople","MeanDeltaCS","CI_Low","CI_High","HolmFWERP"]);
T=sortrows(T,'Task');
assert(isequal(T.Task,(1:6)'),'Expected all six primary Rest comparisons.');
A=music2_extra_read(fullfile(D,'SLOW_COMPARATORS','SLOW_MATCHED_CHANGES.csv'), ...
    ["Feature","Edge","PersonID"],["Task","DeltaCS","DeltaComparator"]);
A=A(A.Feature=="PowerAdjustedCS" & isfinite(A.DeltaCS) & isfinite(A.DeltaComparator),:);
power=music2_extra_family(A,A.DeltaComparator,"Alpha and beta power adjusted",T.TaskLabel,0);
slow=music2_extra_read(fullfile(D,'SLOW_COMPARATORS','SLOW_NETWORK_SUMMARY.csv'), ...
    "Feature",["Task","NMusicians","MeanDeltaCS","MeanDeltaComparator"]);
pw=sortrows(slow(slow.Feature=="PowerAdjustedCS",:),'Task');
assert(isequal(pw.Task,T.Task) && all(abs(pw.MeanDeltaComparator-power.MeanDeltaCS)<1e-8) && ...
    all(abs(pw.MeanDeltaCS-T.MeanDeltaCS)<1e-8),'Power-adjusted and primary windows do not match.');
progress.update(1);
B=music2_extra_read(fullfile(D,'COMMON_LENGTH_PAIRED_CHANGES.csv'), ...
    ["PersonID","Edge"],["Task","FullDelta","TruncatedDelta"]);
K=music2_extra_read(fullfile(D,'COMMON_LENGTH_SENSITIVITY.csv'), ...
    strings(1,0),["Task","FirstK"]);
k=unique(K.FirstK);
assert(isscalar(k) && isfinite(k) && k>=P.RobustMinSamples && k==fix(k), ...
    'Invalid common trajectory length.');
% FullDelta contains every originally paired edge, including those that
% become unavailable after truncation. Keep these two checks separate.
subset=B(ismember(B.Edge,["F-C","F-P","F-O","C-P","C-O","P-O"]),:);
six=music2_extra_family(subset,subset.FullDelta,"Six edges among F C P O",T.TaskLabel,6);
B=B(isfinite(B.FullDelta) & isfinite(B.TruncatedDelta),:);
duration=music2_extra_family(B,B.TruncatedDelta, ...
    "First "+string(k)+" consecutive windows",T.TaskLabel,0);
writetable([power;six;duration],fullfile(V,'Exploratory_exact_tests.csv'));
progress.update(2);

R=P.IAAFTReplicates;
E=music2_extra_read(fullfile(D,'ALL_EDGES_ALL_GEOMETRIES.csv'), ...
    ["File","Edge"],["Dyad","Musician","Task","WindowSeconds","Overlap","SignedCS", ...
    "NWindows","PairedWindows","SurrogateP","AbsCS","NullMeanAbsCS","SurvivesShift"]);
assert(~any(E.Dyad==9),'Dyad 9 must be excluded.');
tested=E(isfinite(E.SurrogateP),:);
E=E(abs(E.WindowSeconds-P.WindowSeconds)<1e-9 & ...
    abs(E.Overlap-P.Overlap)<1e-12 & isfinite(E.SignedCS),:);
assert(~isempty(E),'No finite primary CS edges to validate.');
E.PersonID="D"+string(E.Dyad)+"_B"+string(E.Musician);
fields=strings(1,0);
if R>0,fields="IAAFTDelta_"+string(1:R);end
W=music2_extra_read(fullfile(D,'MDEA_WINDOW_DIAGNOSTICS','CHANNEL_WINDOWS.csv'), ...
    ["File","ROI"],["Window","ObservedDelta","Transitions","StartSample","WindowSamples","FsHz",fields]);
progress.update(3);
[X,H]=music2_extra_edges(W,E,fields,P.RobustMinSamples);
med=median(W.ObservedDelta,'omitnan');
clear W
progress.update(4);
QC=music2_extra_read(fullfile(D,'ALL_GROUP_QC.csv'),["File","Group"], ...
    ["WindowSeconds","Overlap","NChannels"]);
QC=QC(QC.Group=="Temporal" & QC.WindowSeconds==P.WindowSeconds & QC.Overlap==P.Overlap,:);
[L,rate,counts]=music2_matched_levels(E,H,T,slow,QC);
writetable(rate,fullfile(V,'Crossing_rate_exact_tests.csv'));
writetable(L,fullfile(Q,'MatchedLevels.csv'));
counts.NPrimaryEdges=height(E);
counts.MaxEdgeReconstructionError=max(abs(X(:,1)-E.SignedCS));
counts.MedianObservedDelta=med;
progress.update(5);
net=table();
if R>0
    [net,coverage]=music2_extra_networks(E,X,T);
    writetable(net,fullfile(V,'Exploratory_IAAFT_networks.csv'));
    writetable(coverage,fullfile(V,'IAAFT_NETWORK_COVERAGE.csv'));
    assert(all(coverage.NOriginalEdges==coverage.NMatchedEdges) && ...
        all(coverage.NMatchedMusicians==T.NPeople),'IAAFT networks differ in edge coverage.');
end
assert(isequal(power.NMusicians,T.NPeople) && isequal(six.NMusicians,T.NPeople) && ...
    isequal(duration.NMusicians,T.NPeople) && isequal(rate.NMusicians,T.NPeople), ...
    'The manuscript tables require matched musician counts across analyses.');
progress.update(6);
music2_paper_tables(Q,T,power,six,duration,net,rate,L,k);
music2_paper_summary(Q,D,src,counts,tested,L,net,T,power,six,duration,rate,P);
fid=fopen(fullfile(V,'EXPLORATORY_METHODS.txt'),'w');
assert(fid>=0,'Could not open the exploratory methods file.');
closer=onCleanup(@()fclose(fid)); %#ok<NASGU>
fprintf(fid,['These checks are exploratory. The primary six task-versus-Rest results are unchanged.\n' ...
    'Average paired signed changes across usable edges within each musician, then average musicians equally.\n' ...
    'Power adjustment uses partial Spearman CS with alpha and beta power in both regions.\n' ...
    'The fixed-edge check requires all six paired edges among F, C, P and O.\n' ...
    'The common-duration check retains the first %d windows and the edges valid at both lengths.\n' ...
    'Each two-sided test enumerates all 2^n musician sign patterns under sign symmetry and independence.\n' ...
    'Compare absolute sums, counting ties within 2e-12. Require at least eight musicians for inference.\n' ...
    'Apply Holm separately within each family of six Rest comparisons. Shared performances may induce dependence.\n'],k);
if R>0
    fprintf(fid,['\nFor each of %d IAAFT replicates, average channel exponents within each ROI and window.\n' ...
        'Compute Spearman CS on the same paired windows and subtract the same musician and edge at Rest.\n' ...
        'Use only paired edges with full observed and surrogate support across all replicates.\n' ...
        'IAAFT_NETWORK_COVERAGE lists the original and matched sample sizes and reconstruction errors.\n' ...
        'The mean surrogate change averages replicate-specific changes after computing CS.\n' ...
        'In Table S1, G is the observed task-minus-Rest change minus the mean IAAFT change per musician.\n' ...
        'NPositive counts musicians with G > 0. NSignPatterns counts all sign assignments per condition.\n' ...
        'ExactTwoSidedP and HolmWithinSixP refer to G, with Holm correction over these six tests alone.\n' ...
        'Each musician contributes one difference per task. Inference is conditional on these replicates.\n' ...
        'Independent window and channel randomization disrupts shared samples and channel alignment.\n' ...
        'These reference values cannot isolate nonlinear dynamics or quantify pure estimator noise.\n'],R);
else
    fprintf(fid,'\nIAAFT was disabled. No surrogate networks were estimated.\n');
end
fprintf(fid,['\nTable S2 uses partial Spearman correlation with an intercept and both regional crossing rates.\n' ...
    'Rates are mean stripe transitions per second across channels with finite observed exponents.\n' ...
    'This exploratory test has its own six-condition Holm correction. No power covariates enter it.\n' ...
    'Table S3 uses signed correlations of the first and last floor((N-1)/2) consecutive windows.\n' ...
    'The halves do not share EEG samples. Differences within a recording are descriptive.\n' ...
    'Rest is matched separately to each task. The summary also reports Rest across all musicians once.\n' ...
    'DFA1 refers to correlations between regional trajectories, not changes in the exponent itself.\n']);
progress.update(7);
end

function music2_paper_tables(Q,T,power,six,duration,net,rate,L,k)
% CSV columns retain numerical precision. Each TeX fragment is the corresponding
% tabular* block, ready to place inside the manuscript's existing table float.
n=T.NPeople;
labels=T.TaskLabel;
A=table(labels,n,T.MeanDeltaCS,T.CI_Low,T.CI_High,T.HolmFWERP, ...
    power.MeanDeltaCS,power.HolmWithinSixP,'VariableNames', ...
    {'Condition','N','MeanDeltaCS','BCaLow','BCaHigh','PrimaryHolmP', ...
     'PowerAdjustedDeltaCS','PowerAdjustedHolmP'});
h=["\setlength{\tabcolsep}{6pt}"
    "\begin{tabular*}{\textwidth}{@{\extracolsep{\fill}}lrrrrrr@{}}"
    "\toprule"
    "& & \multicolumn{3}{c}{Primary analysis} & \multicolumn{2}{c}{Power-adjusted analysis}\\"
    "\cmidrule(lr){3-5}\cmidrule(l){6-7}"
    "Condition & $n$ & Mean $\Delta CS$ & 95\% BCa interval & Holm $p$ & Mean $\Delta CS$ & Holm $p$\\"
    "\midrule"];
rows=labels+" & "+string(n)+" & $"+compose("%+.4f",T.MeanDeltaCS)+ ...
    "$ & $["+compose("%.4f",T.CI_Low)+", "+compose("%.4f",T.CI_High)+ ...
    "]$ & "+compose("%.4f",T.HolmFWERP)+" & $"+compose("%+.4f",power.MeanDeltaCS)+ ...
    "$ & "+compose("%.4f",power.HolmWithinSixP)+"\\";
music2_write_table(Q,'Table1',A,h,rows);
if ~isempty(net)
    Z=net{:,startsWith(net.Properties.VariableNames,'SurrogateDeltaCS_')};
    assert(all(isfinite(Z(:))),'Incomplete IAAFT replicate means.');
    lo=min(Z,[],2);hi=max(Z,[],2);
    assert(isequal(net.NMusicians,n) && all(isfinite(net.HolmWithinSixP)), ...
        'Table S1 requires complete IAAFT contrasts and exact tests in all six conditions.');
    B=table(labels,n,six.MeanDeltaCS,six.HolmWithinSixP,duration.MeanDeltaCS, ...
        duration.HolmWithinSixP,net.MeanSurrogateDeltaCS,lo,hi, ...
        net.ObservedMinusMeanReference,net.HolmWithinSixP, ...
        'VariableNames',{'Condition','N','SixEdgeDeltaCS','SixEdgeHolmP','FirstKDeltaCS', ...
        'FirstKHolmP','IAAFTMean','IAAFTMin','IAAFTMax','ObservedMinusIAAFT','IAAFTHolmP'});
    h=["\small"
        "\setlength{\tabcolsep}{3pt}"
        "\begin{tabular*}{\linewidth}{@{\extracolsep{\fill}}lr rr rr rr rr@{}}"
        "\toprule"
        "& &\multicolumn{2}{c}{Six shared edges} &\multicolumn{2}{c}{First "+string(k)+" windows} &\multicolumn{2}{c}{IAAFT surrogates} &\multicolumn{2}{c}{Observed $-$ IAAFT}\\"
        "\cmidrule(lr){3-4}\cmidrule(lr){5-6}\cmidrule(lr){7-8}\cmidrule(l){9-10}"
        "Condition & $n$ & $\Delta\mathrm{CS}$ & $p_{\mathrm{H}}$ & $\Delta\mathrm{CS}$ & $p_{\mathrm{H}}$ & Mean $\Delta\mathrm{CS}$ & Range & Mean $G$ & $p_{\mathrm{H}}$\\"
        "\midrule"];
    rows=labels+" & "+string(n)+" & $"+compose("%.4f",six.MeanDeltaCS)+ ...
        "$ & $"+compose("%.5f",six.HolmWithinSixP)+"$ & $"+compose("%.4f",duration.MeanDeltaCS)+ ...
        "$ & $"+compose("%.5f",duration.HolmWithinSixP)+"$ & $"+compose("%.4f",net.MeanSurrogateDeltaCS)+ ...
        "$ & $["+compose("%.4f",lo)+", "+compose("%.4f",hi)+"]$ & $"+ ...
        compose("%+.4f",net.ObservedMinusMeanReference)+"$ & $"+compose("%.5f",net.HolmWithinSixP)+"$\\";
    music2_write_table(Q,'TableS1',B,h,rows);
else
    warning('Music2:NoIAAFT','IAAFT is disabled. Table S1 requires the default eight replicates.');
end
m=[n L.OriginalChange L.RateAdjustedChange rate.HolmWithinSixP];
v=[m.' [NaN;mean(m(:,2));mean(m(:,3));NaN]];
C=array2table(v,'VariableNames',[cellstr(labels(:))' {'Mean'}]);
C=addvars(C,["n";"Unadjusted DeltaCS";"Rate-adjusted DeltaCS";"Rate-adjusted Holm p"], ...
    'Before',1,'NewVariableNames','Measure');
h=["\setlength{\tabcolsep}{3pt}"
    "\begin{tabular*}{\linewidth}{@{\extracolsep{\fill}}lrrrrrrr@{}}"
    "\toprule"
    " & "+strjoin(labels.'," & ")+" & Mean\\"
    "\midrule"];
rows=["$n$ & "+strjoin(string(n).'," & ")+" & ---\\"
    "Unadjusted $\Delta\mathrm{CS}$ & $"+strjoin(compose("%+.4f",v(2,:).').',"$ & $")+"$\\"
    "Rate-adjusted $\Delta\mathrm{CS}$ & $"+strjoin(compose("%+.4f",v(3,:).').',"$ & $")+"$\\"
    "Rate-adjusted $p_{\mathrm H}$ & $"+strjoin(compose("%.5f",rate.HolmWithinSixP).',"$ & $")+"$ & ---\\"];
music2_write_table(Q,'TableS2',C,h,rows);
names={'OriginalRest','OriginalTask','OriginalChange','EarlyRest','EarlyTask','EarlyChange', ...
    'LateRest','LateTask','LateChange'};
v=L{:,names};
v=[v;mean(v,1)];
D=[table([labels;"Mean"],[n;NaN],'VariableNames',{'Condition','N'}), ...
    array2table(v,'VariableNames',names)];
h=["\setlength{\tabcolsep}{3pt}"
    "\begin{tabular*}{\linewidth}{@{\extracolsep{\fill}}lr rrr rrr rrr@{}}"
    "\toprule"
    "& & \multicolumn{3}{c}{Full recording} & \multicolumn{3}{c}{Early portion} & \multicolumn{3}{c}{Late portion}\\"
    "\cmidrule(lr){3-5}\cmidrule(lr){6-8}\cmidrule(l){9-11}"
    "Condition & $n$ & Rest & Task & $\Delta\mathrm{CS}$ & Rest & Task & $\Delta\mathrm{CS}$ & Rest & Task & $\Delta\mathrm{CS}$\\"
    "\midrule"];
rows=D.Condition+" & "+[string(n);"---"];
for j=1:9
    fmt="%.4f";if mod(j,3)==0,fmt="%+.4f";end
    rows=rows+" & $"+compose(fmt,v(:,j))+"$";
end
rows=rows+"\\";
music2_write_table(Q,'TableS3',D,h,[rows(1:6);"\midrule";rows(7)]);
end

function music2_write_table(Q,name,A,headers,rows)
assert(~any(contains(rows,["NaN","Inf","<missing>"])), ...
    'Incomplete estimates in %s. Check window support and sample sizes.',name);
writetable(A,fullfile(Q,[name '.csv']));
sizeLine=strings(0,1);
if ~strcmp(name,'TableS1'),sizeLine="\small";end
lines=["\begingroup";sizeLine;headers(:);rows(:);"\bottomrule";"\end{tabular*}";"\endgroup"];
writelines(lines,fullfile(Q,[name '.tex']));
end

function music2_paper_summary(Q,D,src,S,tested,L,net,T,power,six,duration,rate,P)
% Keep means over condition estimates distinct from means over 60 edge cells
% or thousands of individual recording/edge observations.
G=music2_extra_read(fullfile(src,'GLOBAL_540_CONTRAST_FDR.csv'),strings(1,0), ...
    ["WindowSeconds","Overlap","MeanDeltaCS","QwithinEdge","GlobalBH","GlobalBY"]);
primary=abs(G.WindowSeconds-P.WindowSeconds)<1e-9 & abs(G.Overlap-P.Overlap)<1e-12;
v=G.MeanDeltaCS(primary);
S.NPrimaryCells=numel(v);S.PositivePrimaryCells=nnz(v>0);
S.PrimaryCellMin=min(v);S.PrimaryCellMean=mean(v);S.PrimaryCellMax=max(v);
S.MusicianMeanDeltaCS=mean(T.MeanDeltaCS);
S.MusicianMeanPowerAdjusted=mean(power.MeanDeltaCS);
S.MusicianMeanRateAdjusted=mean(rate.MeanDeltaCS);
S.MusicianMeanSixEdges=mean(six.MeanDeltaCS);
S.MusicianMeanFirstK=mean(duration.MeanDeltaCS);
S.DFA1MeanCorrelationChange=mean(L.DFA1CorrelationChange);
S.DFA1DecreasingConditions=nnz(L.DFA1CorrelationChange<0);
S.MeanEarlyChange=mean(L.EarlyChange);S.MeanLateChange=mean(L.LateChange);
S.SmallerLateChanges=nnz(L.LateChange<L.EarlyChange);
S.TestableShifts=height(tested);S.RestShifts=nnz(tested.Task==0);
S.SurvivingShifts=nnz(tested.SurvivesShift==1);
S.SurvivingPercent=100*S.SurvivingShifts/S.TestableShifts;
S.MeanAbsCS=mean(tested.AbsCS);S.MeanShiftAbsCS=mean(tested.NullMeanAbsCS);
S.GridCells=height(G);S.PositiveGridCells=nnz(G.MeanDeltaCS>0);
S.GridMean=mean(G.MeanDeltaCS);
S.WithinEdgeBH=nnz(G.QwithinEdge<.05);S.GlobalBH=nnz(G.GlobalBH<.05);
S.GlobalBY=nnz(G.GlobalBY<.05);
for ws=P.SweepWindowSeconds
    name=sprintf('MeanWindow%dp%ds',floor(ws),round(10*mod(ws,1)));
    S.(name)=mean(G.MeanDeltaCS(abs(G.WindowSeconds-ws)<1e-9));
end
if ~isempty(net)
    Z=net{:,startsWith(net.Properties.VariableNames,'SurrogateDeltaCS_')};
    S.SurrogateTaskMeans=numel(Z);S.NegativeSurrogateTaskMeans=nnz(Z<0);
    S.MeanSurrogateDeltaCS=mean(Z(:));
    S.MeanObservedMinusIAAFT=mean(net.ObservedMinusMeanReference);
    for i=1:height(net)
        S.(sprintf('IAAFTDifference_T%02d',net.Task(i)))=net.ObservedMinusMeanReference(i);
        S.(sprintf('IAAFTHolmP_T%02d',net.Task(i)))=net.HolmWithinSixP(i);
    end
    B=music2_extra_read(fullfile(D,'MDEA_WINDOW_DIAGNOSTICS','SERIES_SPREAD.csv'), ...
        "Level","TrajectoryVarianceRatio");
    ratio=B.TrajectoryVarianceRatio(B.Level=="ROI" & isfinite(B.TrajectoryVarianceRatio));
    S.NRegionalVariances=numel(ratio);S.ObservedVarianceHigher=nnz(ratio<1);
end
writetable(struct2table(S),fullfile(Q,'Results.csv'));
music2_paper_check(Q,S);
end

function music2_paper_check(Q,S)
% Reference values are used only after all estimates have been computed and
% written. This diagnostic never substitutes manuscript numbers for results.
ref={ ...
    'Recordings',108,0; 'NRest',16,0; 'NPrimaryEdges',836,0; 'NPairedEdges',712,0;
    'NSixEdges',52,0; 'NTenEdges',40,0; 'TemporalZero',28,0; 'TemporalOne',33,0;
    'MusiciansChangingTemporalCount',0,0; 'MedianObservedDelta',.5259,4;
    'PrimaryCellMean',.1714,4; 'MusicianMeanDeltaCS',.1761,4;
    'MusicianMeanPowerAdjusted',.1842,4; 'MusicianMeanRateAdjusted',.1929,4;
    'MusicianMeanSixEdges',.1768,4; 'MusicianMeanFirstK',.2112,4;
    'DFA1MeanCorrelationChange',-.0546,4; 'DFA1DecreasingConditions',6,0;
    'MeanEarlyChange',.2044,4; 'MeanLateChange',.1381,4; 'SmallerLateChanges',5,0;
    'RestEarly',.3802,4; 'RestLate',.4338,4;
    'MeanWindow3p2s',.210,3; 'MeanWindow6p4s',.167,3; 'MeanWindow9p6s',.138,3;
    'NPrimaryCells',60,0; 'PositivePrimaryCells',60,0; 'PrimaryCellMin',.027,3; 'PrimaryCellMax',.315,3;
    'TestableShifts',7524,0; 'RestShifts',1116,0; 'SurvivingShifts',5761,0;
    'MeanAbsCS',.539,3; 'MeanShiftAbsCS',.115,3; 'GridCells',540,0;
    'PositiveGridCells',531,0; 'GridMean',.1717,4; 'WithinEdgeBH',285,0;
    'GlobalBH',228,0; 'GlobalBY',71,0; 'SurrogateTaskMeans',48,0;
    'NegativeSurrogateTaskMeans',48,0; 'MeanSurrogateDeltaCS',-.0555,4;
    'MeanObservedMinusIAAFT',0.2317,4;
    'IAAFTDifference_T01',0.2279,4; 'IAAFTHolmP_T01',0.00122,5;
    'IAAFTDifference_T02',0.2363,4; 'IAAFTHolmP_T02',0.00073,5;
    'IAAFTDifference_T03',0.2137,4; 'IAAFTHolmP_T03',0.00189,5;
    'IAAFTDifference_T04',0.2551,4; 'IAAFTHolmP_T04',0.00122,5;
    'IAAFTDifference_T05',0.2576,4; 'IAAFTHolmP_T05',0.00073,5;
    'IAAFTDifference_T06',0.1995,4; 'IAAFTHolmP_T06',0.00189,5;
    'NRegionalVariances',479,0; 'ObservedVarianceHigher',477,0};
name=string(ref(:,1));expected=cell2mat(ref(:,2));digits=cell2mat(ref(:,3));
actual=nan(size(expected));pass=false(size(expected));
for j=1:numel(name)
    if isfield(S,char(name(j)))
        actual(j)=S.(char(name(j)));
        pass(j)=round(actual(j),digits(j))==expected(j);
    end
end
writetable(table(name,actual,expected,digits,pass,'VariableNames', ...
    {'Metric','Computed','Reported','Decimals','Matches'}),fullfile(Q,'Revision9_checks.csv'));
if ~all(pass)
    warning('Music2:Reference','%d checks differ from revision 9. See Revision9_checks.csv.',nnz(~pass));
end
end

function music2_collect_paper(OUT,Q,main,supp,P)
% Collect the manuscript's aggregate exports by explicit names. Never
% recursively publish a result tree with subject codes or checkpoints.
D=fullfile(OUT,'FULL_COHORT_ROBUSTNESS');
U=fullfile(OUT,'UNIFIED_PUBLICATION');
V=fullfile(U,'STATISTICAL_VALIDATION');
F=fullfile(Q,'figures');
A=fullfile(Q,'analysis_tables');
if ~isfolder(F),mkdir(F);end
if ~isfolder(A),mkdir(A);end
tables=["Table1","TableS2","TableS3"];
if P.IAAFTReplicates>0,tables=[tables "TableS1"];end
for name=tables
    assert(isfile(fullfile(Q,name+".csv")) && isfile(fullfile(Q,name+".tex")), ...
        'Missing manuscript table %s.',name);
end
music2_collect_csv(A,OUT,["EDGE_ORDER","ROI_DEFINITIONS"]);
music2_collect_csv(A,D,["COMMON_LENGTH_SENSITIVITY","CS_CIRCULAR_SHIFT_NULL_SUMMARY", ...
    "CS_VS_CONVENTIONAL_EEG_CORRELATION","EDGE_DENOMINATORS_BY_TASK", ...
    "PLV_MATCHED_TASK_VS_REST_BY_GEOMETRY","RAW_EEG_MATCHED_TASK_VS_REST_BY_GEOMETRY", ...
    "SIGNED_CS_MATCHED_TASK_VS_REST_BY_GEOMETRY","SPECTRAL_CONVENTIONAL_MATCHED_TASK_VS_REST", ...
    "TASK_EFFECT_GEOMETRY_ROBUSTNESS_SUMMARY"]);
music2_collect_csv(A,fullfile(D,'SLOW_COMPARATORS'), ...
    ["SLOW_EDGE_TASK_MEANS","SLOW_EFFECT_PATTERN","SLOW_NETWORK_SUMMARY"]);
music2_collect_csv(A,fullfile(D,'MDEA_WINDOW_DIAGNOSTICS'),["LAG_GRID","SPREAD_SUMMARY","WINDOW_SUMMARY"]);
music2_collect_csv(A,V,["Exploratory_exact_tests","Crossing_rate_exact_tests","GLOBAL_540_CONTRAST_FDR", ...
    "PRIMARY_6p4s_50pct_COMPLETE_PRIMARY_RESULTS","PRIMARY_6p4s_50pct_NETWORK_SIX_TASK_HOLM", ...
    "PRIMARY_TEN_EDGE_SENSITIVITY"]);
if P.IAAFTReplicates>0,music2_collect_csv(A,V,"Exploratory_IAAFT_networks");end
if main
    music2_collect_csv(A,D,"EFFECT_PATTERN_CORRESPONDENCE");
    primary=fullfile(OUT,'FIGURES','MAIN');
    music2_collect_csv(A,primary,["OBSERVED_EXAMPLES","FIG04_SCALE"]);
    for j=1:8
        file=sprintf('Fig%02d.pdf',j);
        copyfile(fullfile(primary,'VECTOR_PDF',file),fullfile(F,file));
    end
end
if supp
    music2_collect_csv(A,fullfile(OUT,'UNIFIED_VALIDATION'), ...
        ["MATCHED_STRIPE_SUMMARY","PRIMARY_SUPPLEMENT_EXACT_MATCH"]);
    music2_collect_csv(A,fullfile(OUT,'STRIPE_SIZE_SENSITIVITY'), ...
        ["STRIPE_CHOICE_DIAGNOSTICS","STRIPE_MATCHED_TASK_VS_REST"]);
    music2_collect_csv(A,fullfile(OUT,'V15_ESTIMATOR_RENEWAL_DIAGNOSTICS'), ...
        ["MU_FIT_QC_BY_STRIPE","STRIPE_DECISION_SUMMARY","V12_RENEWAL_CONTROL_CALIBRATION", ...
        "V9_FACTORIAL_SUMMARY","S1_STRIPE_DIAGNOSTICS","S2_INTERVAL_ORDER","S2_RESIDUAL_LIFE","S2_CONTROLS"]);
    names=["S01_MDEA_SCALING","S02_STRIPE_VALIDATION","S03_SURVIVAL_FITS", ...
        "S04_MATCHED_STRIPE_CS","S05_RENEWAL_DEPENDENCE_AGING","S06_RENEWAL_CONTROLS","S07_GLOBAL_MULTIPLICITY"];
    for name=names
        file=name+".pdf";
        copyfile(fullfile(U,'SUPPLEMENTARY',file),fullfile(F,file));
    end
end
end

function music2_collect_csv(dest,source,names)
for name=names
    file=name+".csv";
    path=fullfile(source,file);
    info=dir(path);
    assert(isscalar(info) && info.bytes>0,'Missing or empty result %s.',path);
    copyfile(path,fullfile(dest,file));
end
end

function A=music2_extra_read(path,textVars,numVars)
% Explicit types prevent automatic conversion of ROI codes or musician IDs.
assert(isfile(path),'Required result table is missing: %s',path);
opt=detectImportOptions(path,'Delimiter',',','VariableNamingRule','preserve');
cols=cellstr([textVars,numVars]);
assert(all(ismember(cols,opt.VariableNames)),'Unexpected result columns in %s.',path);
if ~isempty(textVars),opt=setvartype(opt,cellstr(textVars),'string');end
opt=setvartype(opt,cellstr(numVars),'double');
opt.SelectedVariableNames=cols;
A=readtable(path,opt);
end

function S=music2_extra_family(A,x,label,labels,required)
% One musician contributes one scalar, independent of usable edge count.
assert(height(A)==numel(x) && all(ismember(A.Task,1:6)),'Invalid sensitivity rows.');
assert(numel(unique(A.PersonID+"|"+string(A.Task)+"|"+A.Edge))==height(A), ...
    'Duplicate musician, task and edge in a sensitivity table.');
S=table(repmat(string(label),6,1),(1:6)',string(labels(:)),zeros(6,1),zeros(6,1), ...
    zeros(6,1),nan(6,1),nan(6,1),'VariableNames',{'Analysis','Task','TaskLabel', ...
    'NMusicians','NPositive','NSignPatterns','MeanDeltaCS','ExactTwoSidedP'});
for t=1:6
    use=A.Task==t & isfinite(x);
    if ~any(use),continue;end
    [~,~,id]=unique(A.PersonID(use));
    values=accumarray(id,x(use),[],@mean);
    if required>0,values=values(accumarray(id,1)==required);end
    n=numel(values);
    assert(n<=16,'Unexpected sample size for the Music2 cohort.');
    if n==0,continue;end
    S.NMusicians(t)=n;
    S.NPositive(t)=nnz(values>0);
    S.MeanDeltaCS(t)=mean(values);
    if n<8,continue;end
    patterns=2^n;
    masks=uint32((0:patterns-1)');
    sums=zeros(patterns,1);
    for j=1:n
        sums=sums+(2*double(bitget(masks,j))-1).*values(j);
    end
    S.NSignPatterns(t)=patterns;
    S.ExactTwoSidedP(t)=nnz(abs(sums)>=abs(sum(values))-2e-12)/patterns;
end
S.HolmWithinSixP=final_holm(S.ExactTwoSidedP);
end

function [X,H]=music2_extra_edges(W,E,fields,minN)
% Columns of X are observed CS followed by one CS per IAAFT replicate.
% Average within-window channel estimates first, then rank the trajectories.
[~,~,edges,I,J,~,codes]=music2_regions();
[ok,edge]=ismember(E.Edge,string(edges));
assert(all(ok),'Unrecognized primary edge label.');
[ok,region]=ismember(W.ROI,string(codes));
assert(all(ok) && all(isfinite(W.Window) & W.Window>=1 & W.Window==fix(W.Window)), ...
    'Invalid ROI or window in channel diagnostics.');
[files,~,file]=unique(W.File);
[known,rec]=ismember(E.File,files);
assert(all(known),'A primary recording is absent from the channel diagnostics.');
[group,f,g,w]=findgroups(file,region,W.Window);
valid=isfinite(W.ObservedDelta);
n=numel(f);
counts=accumarray(group(valid),1,[n 1]);
Y=nan(n,numel(fields)+1);
names=["ObservedDelta",fields];
for j=1:numel(names)
    v=W.(char(names(j)));
    keep=valid & isfinite(v);
    received=accumarray(group(keep),1,[n 1]);
    total=accumarray(group(keep),v(keep),[n 1]);
    ok=counts>0 & received==counts;
    Y(ok,j)=total(ok)./counts(ok);
end
nc=size(Y,2);
X=nan(height(E),nc);
H=nan(height(E),4);
if nargout>1
    % Compute the regional mean before dividing by the fixed window duration.
    % Taking the mean of floating point channel rates can break exact rank ties.
    assert(all(isfinite(W.Transitions(valid)) & W.Transitions(valid)>=0), ...
        'A contributing channel lacks its stripe count.');
    width=accumarray(file,W.WindowSamples,[],@min);
    fs=accumarray(file,W.FsHz,[],@min);
    assert(all(width(file)==W.WindowSamples & fs(file)==W.FsHz & fs(file)>0), ...
        'Channel windows differ in duration within a recording.');
    step=round(width/2);
    assert(all(W.StartSample==1+(W.Window-1).*step(file)), ...
        'Expected consecutive windows with 50 percent primary overlap.');
    total=accumarray(group(valid),W.Transitions(valid),[n 1]);
    Y(:,nc+1)=(total./counts)./(width(f)./fs(f));
end
for k=1:numel(files)
    rows=(f==k);
    N=max(w(rows));
    Z=nan(N*5,size(Y,2));
    Z(sub2ind([N 5],w(rows),g(rows)),:)=Y(rows,:);
    Z=reshape(Z,N,5,size(Y,2));
    for i=find(rec==k)'
        a=reshape(Z(:,I(edge(i)),:),N,[]);
        b=reshape(Z(:,J(edge(i)),:),N,[]);
        mask=isfinite(a(:,1)) & isfinite(b(:,1));
        if nnz(mask)<minN,continue;end
        if nargout>1
            starts=1+(0:N-1)'*step(k);
            [u,v,z,m]=music2_rate_halves([a(:,1) b(:,1)],[a(:,end) b(:,end)],starts,width(k),minN);
            H(i,:)=[u v z m];
        end
        usable=all(isfinite(a(mask,1:nc)) & isfinite(b(mask,1:nc)),1);
        for j=find(usable(:))'
            X(i,j)=music2_sweep_spearman(a(mask,j),b(mask,j));
        end
    end
end
assert(all(isfinite(X(:,1))) && max(abs(X(:,1)-E.SignedCS))<1e-8, ...
    'Reconstructed CS differs from the primary edges. Verify that the inputs come from the same run.');
end

function [N,C]=music2_extra_networks(E,X,T)
% Match task to Rest by musician and edge before averaging. The full
% reconstruction is checked before any incomplete surrogate pairs are removed.
key=E.PersonID+"|"+E.Edge;
assert(numel(unique(key+"|"+string(E.Task)))==height(E),'Nonunique primary edge rows.');
base=find(E.Task==0);
[paired,idx]=ismember(key,key(base));
a=find(paired & E.Task>0);
change=X(a,:)-X(base(idx(a)),:);
R=size(X,2)-1;
values=nan(6,1+R);
C=T(:,{'Task','TaskLabel'});
C.NOriginalMusicians=zeros(6,1);
C.NMatchedMusicians=zeros(6,1);
C.NOriginalEdges=zeros(6,1);
C.NMatchedEdges=zeros(6,1);
C.ReconstructedDeltaCS=nan(6,1);
C.MaxAbsRecordingCSError=repmat(max(abs(X(:,1)-E.SignedCS)),6,1);
for t=1:6
    rows=find(E.Task(a)==t);
    C.NOriginalEdges(t)=numel(rows);
    if isempty(rows)
        assert(T.NPeople(t)==0 && ~isfinite(T.MeanDeltaCS(t)),'Missing primary task pairs.');
        continue
    end
    [~,~,id]=unique(E.PersonID(a(rows)));
    primary=accumarray(id,change(rows,1),[],@mean);
    C.NOriginalMusicians(t)=numel(primary);
    C.ReconstructedDeltaCS(t)=mean(primary);
    assert(numel(primary)==T.NPeople(t) && abs(mean(primary)-T.MeanDeltaCS(t))<1e-8, ...
        'The reconstructed task %d estimate differs from the primary result.',t);
    rows=rows(all(isfinite(change(rows,:)),2));
    C.NMatchedEdges(t)=numel(rows);
    if isempty(rows),continue;end
    [~,~,id]=unique(E.PersonID(a(rows)));
    C.NMatchedMusicians(t)=max(id);
    for j=1:size(change,2)
        values(t,j)=mean(accumarray(id,change(rows,j),[],@mean));
    end
end
N=T(:,{'Task','TaskLabel'});
N.ObservedDeltaCS=values(:,1);
for j=1:R
    N.(sprintf('SurrogateDeltaCS_%d',j))=values(:,j+1);
end
N.MeanSurrogateDeltaCS=mean(values(:,2:end),2);
N.ObservedMinusMeanReference=N.ObservedDeltaCS-N.MeanSurrogateDeltaCS;

% Table S1. On the same paired edges, subtract the mean of the replicate
% changes. Averaging these differences within each musician is equivalent
% to averaging each network first because every replicate uses the same
% edges. A missing replicate excludes the edge from this comparison.
pairs=E(a,{'Task','PersonID','Edge'});
gap=change(:,1)-mean(change(:,2:end),2);
gap(~all(isfinite(change),2))=NaN;
test=music2_extra_family(pairs,gap,"Observed minus mean IAAFT",T.TaskLabel,0);
covered=C.NMatchedMusicians>0;
assert(isequal(test.NMusicians,C.NMatchedMusicians) && ...
    all(abs(test.MeanDeltaCS(covered)-N.ObservedMinusMeanReference(covered))<1e-10), ...
    'The observed-minus-IAAFT test and the matched network means disagree.');
N.NMusicians=test.NMusicians;
N.NPositive=test.NPositive;
N.NSignPatterns=test.NSignPatterns;
N.ExactTwoSidedP=test.ExactTwoSidedP;
N.HolmWithinSixP=test.HolmWithinSixP;
end

function music2_test_extra()
% Small deterministic tests for exact tails, matching and missing replicates.
labels="T"+string((1:6)');
[id,task,e]=ndgrid(1:8,1:6,1:6);
A=table("P"+string(id(:)),task(:),"E"+string(e(:)), ...
    'VariableNames',{'PersonID','Task','Edge'});
d=ones(height(A),1);
S=music2_extra_family(A,d,"Test",labels,6);
assert(all(S.NSignPatterns==256 & S.ExactTwoSidedP==2/256 & S.HolmWithinSixP==12/256));
d(1)=NaN;
S=music2_extra_family(A,d,"Test",labels,6);
assert(S.NMusicians(1)==7 && isnan(S.ExactTwoSidedP(1)) && S.NMusicians(2)==8);
S=music2_extra_family(A,zeros(size(d)),"Test",labels,0);
assert(all(S.ExactTwoSidedP==1 & S.HolmWithinSixP==1));

% With two channels per ROI, ranks are identical at Rest and opposite
% in each task. The second surrogate reverses the direction of every edge.
file="rec"+string((0:6)');
E=table(file,repmat("F-C",7,1),(0:6)',[1;-ones(6,1)],repmat("P1",7,1), ...
    'VariableNames',{'File','Edge','Task','SignedCS','PersonID'});
[record,roi,window,channel]=ndgrid(1:7,1:2,1:8,1:2);
codes=["F";"C"];
x=window(:).*(1-2*double(roi(:)==2 & record(:)>1))+.1*channel(:);
W=table(file(record(:)),codes(roi(:)),window(:),x,x,x.*(1-2*double(roi(:)==2)),x, ...
    'VariableNames',{'File','ROI','Window','ObservedDelta','IAAFTDelta_1','IAAFTDelta_2','IAAFTDelta_3'});
W.IAAFTDelta_3(find(W.File=="rec3",1))=NaN;
X=music2_extra_edges(W,E,"IAAFTDelta_"+string(1:3),8);
T=table((1:6)',labels,ones(6,1),-2*ones(6,1), ...
    'VariableNames',{'Task','TaskLabel','NPeople','MeanDeltaCS'});
[N,C]=music2_extra_networks(E,X,T);
assert(abs(N.ObservedDeltaCS(1)+2)<1e-10 && abs(N.SurrogateDeltaCS_2(1)-2)<1e-10);
assert(abs(N.MeanSurrogateDeltaCS(1)+2/3)<1e-10 && isnan(N.MeanSurrogateDeltaCS(3)));
assert(C.NMatchedEdges(3)==0 && C.NOriginalEdges(3)==1 && sum(C.NMatchedEdges)==5);
assert(N.NMusicians(3)==0 && isnan(N.ExactTwoSidedP(3)) && all(isnan(N.HolmWithinSixP)));

% Two edges and eight replicates per musician still give only 2^8 sign
% patterns. Nonzero Rest baselines also detect subtraction in the wrong order.
[person,condition,edge]=ndgrid(1:8,0:6,1:2);
active=double(condition(:)>0);
obs=.25*(edge(:)-1)+.5*active;
E=table("P"+string(person(:)),condition(:),"E"+string(edge(:)),obs, ...
    'VariableNames',{'PersonID','Task','Edge','SignedCS'});
T.NPeople(:)=8; T.MeanDeltaCS(:)=.5;
sur=-.25+active*repmat([0 .5],1,4);
N=music2_extra_networks(E,[obs sur],T);
assert(all(N.ObservedMinusMeanReference==.25 & N.NPositive==8 & N.NSignPatterns==256));
assert(all(N.ExactTwoSidedP==2/256 & N.HolmWithinSixP==12/256));
N=music2_extra_networks(E,repmat(obs,1,9),T);
assert(all(N.ObservedMinusMeanReference==0 & N.NPositive==0 & N.ExactTwoSidedP==1 & N.HolmWithinSixP==1));
end

function music2_test_revision9(folder)
% Check the regression independently, including tied rates and an odd/even
% split. Altering discarded central windows must not change either half.
rs=RandStream('mt19937ar','Seed',83271);
for n=[19 20]
    start=1+(0:n-1)'*5;
    r=randi(rs,6,n,2);d=randn(rs,n,2)+.4*r;
    [rho,a,b,k]=music2_rate_halves(d,r,start,10,8);
    prec=inv(corrcoef(tiedrank([d r]))); %#ok<MINV>
    ref=-prec(1,2)/sqrt(prec(1,1)*prec(2,2));
    assert(abs(rho-ref)<1e-10 && k==9,'Incorrect partial rank correlation.');
    d(k+1:n-k,:)=1e4;
    [~,a2,b2]=music2_rate_halves(d,r,start,10,8);
    assert(a==a2 && b==b2 && isnan(music2_rate_halves(d,[r(:,1),r(:,1)],start,10,8)));
end

% A small complete cohort exercises the actual CSV reader, grouping, edge
% reconstruction, exact tests and all four publication-table writers.
root=fullfile(folder,'table_test');
D=fullfile(root,'FULL_COHORT_ROBUSTNESS');
V=fullfile(root,'UNIFIED_PUBLICATION','STATISTICAL_VALIDATION');
Q=fullfile(root,'paper');
Wdir=fullfile(D,'MDEA_WINDOW_DIAGNOSTICS');S=fullfile(D,'SLOW_COMPARATORS');
mkdir(V);mkdir(S);mkdir(Wdir);
P=music2_parameters(Music2_settings(),false);P.IAAFTReplicates=8;
[~,~,edges,I,J,~,roi]=music2_regions();
edges=string(edges(5:10));I=I(5:10)-1;J=J(5:10)-1;roi=string(roi(2:5));
[fid,task]=ndgrid(1:8,0:6);
id=fid(:);task=task(:);m=numel(id);
file="file"+string((1:m)');
[record,region,w,c]=ndgrid(1:m,1:4,1:19,1:2);
v=randn(rs,m,4,19,2);
W=table(file(record(:)),reshape(roi(region(:)),[],1),w(:),v(:), ...
    randi(rs,6,numel(c),1),1+5*(w(:)-1),10*ones(numel(c),1),20*ones(numel(c),1), ...
    'VariableNames',{'File','ROI','Window','ObservedDelta','Transitions','StartSample','WindowSamples','FsHz'});
for j=1:8
    W.(sprintf('IAAFTDelta_%d',j))=randn(rs,height(W),1);
end
writetable(W,fullfile(Wdir,'CHANNEL_WINDOWS.csv'));
v=mean(v,4);q=nan(m,6);
for j=1:m
    for e=1:6
        q(j,e)=music2_sweep_spearman(v(j,I(e),:),v(j,J(e),:));
    end
end
[f,e]=ndgrid(1:m,1:6);f=f(:);e=e(:);p=ones(size(f));
E=table(file(f),reshape(edges(e),[],1),ceil(id(f)/2),1+mod(id(f)-1,2),task(f), ...
    6.4*p,.5*p,q(:),19*p,19*p,.1*p,abs(q(:)),.1*p,0*p, ...
    'VariableNames',{'File','Edge','Dyad','Musician','Task','WindowSeconds','Overlap', ...
    'SignedCS','NWindows','PairedWindows','SurrogateP','AbsCS','NullMeanAbsCS','SurvivesShift'});
writetable(E,fullfile(D,'ALL_EDGES_ALL_GEOMETRIES.csv'));
F=table(file,repmat("Temporal",m,1),6.4*ones(m,1),.5*ones(m,1),zeros(m,1), ...
    'VariableNames',{'File','Group','WindowSeconds','Overlap','NChannels'});
writetable(F,fullfile(D,'ALL_GROUP_QC.csv'));
mask=task(f)>0;
b=id(f(mask))+(e(mask)-1)*m;
x=q(mask)-q(b);
A=table("M"+string(id(f(mask))),E.Edge(mask),E.Task(mask),x,x, ...
    'VariableNames',{'PersonID','Edge','Task','FullDelta','TruncatedDelta'});
writetable(A,fullfile(D,'COMMON_LENGTH_PAIRED_CHANGES.csv'));
A.Properties.VariableNames(4:5)={'DeltaCS','DeltaComparator'};
A.Feature=repmat("PowerAdjustedCS",height(A),1);
writetable(A,fullfile(S,'SLOW_MATCHED_CHANGES.csv'));
t=(1:6)';o=ones(6,1);mu=accumarray(A.Task,x,[],@mean);
T=table(t,"T"+string(t),8*o,mu,mu-.1,mu+.1,.01*o,'VariableNames', ...
    {'Task','TaskLabel','NPeople','MeanDeltaCS','CI_Low','CI_High','HolmFWERP'});
writetable(T,fullfile(V,'PRIMARY_6p4s_50pct_COMPLETE_PRIMARY_RESULTS.csv'));
writetable(table(t,19*o,'VariableNames',{'Task','FirstK'}),fullfile(D,'COMMON_LENGTH_SENSITIVITY.csv'));
B=table(t,repmat("PowerAdjustedCS",6,1),8*o,mu,mu, ...
    'VariableNames',{'Task','Feature','NMusicians','MeanDeltaCS','MeanDeltaComparator'});
C=B;C.Feature(:)="DFA1";
writetable([B;C],fullfile(S,'SLOW_NETWORK_SUMMARY.csv'));
G=table(6.4*o,.5*o,mu,.1*o,.2*o,.3*o,'VariableNames', ...
    {'WindowSeconds','Overlap','MeanDeltaCS','QwithinEdge','GlobalBH','GlobalBY'});
writetable(G,fullfile(V,'GLOBAL_540_CONTRAST_FDR.csv'));
writetable(table("ROI",.5,'VariableNames',{'Level','TrajectoryVarianceRatio'}),fullfile(Wdir,'SERIES_SPREAD.csv'));
% A synthetic cohort deliberately does not match the published reference.
state=warning('off','Music2:Reference');
clean=onCleanup(@()warning(state)); %#ok<NASGU>
progress=struct('update',@(~) []);
music2_extra_checks(root,P,progress,V,Q);
for name=["Table1","TableS1","TableS2","TableS3"]
    text=fileread(fullfile(Q,name+".tex"));
    assert(contains(text,'\bottomrule') && ~contains(text,'NaN') && isfile(fullfile(Q,name+".csv")));
end
L=readtable(fullfile(Q,'MatchedLevels.csv'));
net=readtable(fullfile(V,'Exploratory_IAAFT_networks.csv'));
tab=readtable(fullfile(Q,'TableS1.csv'));
assert(all(net.NSignPatterns==256) && all(net.NMusicians==8));
assert(all(abs(tab.ObservedMinusIAAFT-net.ObservedMinusMeanReference)<1e-10));
assert(all(abs(tab.IAAFTHolmP-net.HolmWithinSixP)<1e-12));
assert(contains(fileread(fullfile(Q,'TableS1.tex')),'Observed $-$ IAAFT'));
assert(max(abs(L.OriginalChange-mu))<1e-9 && all(isfinite(L.RateAdjustedChange)));
assert(max(abs(L.EarlyChange-L.EarlyTask+L.EarlyRest))<1e-9);
end

%% Automatic result archive

function archivePath=music2_zip_results(OUT,progress)
% Close the diary and all result files before calling this helper.
% Keep the result tree intact. A later run gets a new, numbered ZIP.
assert(usejava('jvm'),'Music2:ZipJVM', ...
    'ZIP verification needs the bundled Java runtime. The result folder is intact.');
[ok,info]=fileattrib(char(OUT));
assert(ok && isscalar(info) && info.directory,'Music2:ZipFolder', ...
    'Expected one existing Music2 output folder.');
rootObject=java.io.File(info.Name);
assert(~java.nio.file.Files.isSymbolicLink(rootObject.toPath()), ...
    'Music2:ZipLink','Choose the actual run folder instead of a link.');
root=char(rootObject.getCanonicalPath());
[parent,base,ext]=fileparts(root);
runName=[base ext];
assert(~isempty(parent) && ~isempty(runName),'Music2:ZipFolder','Cannot archive a drive root.');
[relative,bytes,mtime]=music2_zip_inventory(root,runName);
assert(~isempty(relative),'Music2:ZipEmpty','No output files in %s.',root);
progress.update(1);

% Explicit paths relative to the run's parent retain a single top-level
% folder, even for an output root containing other results or raw EEG.
stage=[tempname(parent) '.zip'];
removePartial=onCleanup(@()music2_remove_zip_stage(stage)); %#ok<NASGU>
zip(stage,relative,parent);
progress.update(2);
music2_verify_zip(stage,relative,bytes);
[after,afterBytes,afterTime]=music2_zip_inventory(root,runName);
assert(isequal(relative,after) && isequal(bytes,afterBytes) && isequal(mtime,afterTime), ...
    'Music2:ZipChanged','Results changed while archiving. Retry with the result files closed.');

archivePath=[root '.zip'];
number=0;
while isfile(archivePath) || isfolder(archivePath)
    number=number+1;
    archivePath=sprintf('%s_%02d.zip',root,number);
end
[ok,msg]=movefile(stage,archivePath);
assert(ok,'Music2:ZipMove','Could not publish the verified ZIP. %s',msg);
progress.update(3);
end

function [relative,bytes,mtime]=music2_zip_inventory(root,runName)
% Walk one level at a time so links are checked before descending.
folders={root};relative=cell(0,1);bytes=zeros(0,1);mtime=zeros(0,1);
while ~isempty(folders)
    folder=folders{end};folders(end)=[];
    entries=dir(fullfile(folder,'*'));
    for k=1:numel(entries)
        item=entries(k);
        if strcmp(item.name,'.') || strcmp(item.name,'..'),continue;end
        path=fullfile(folder,item.name);
        file=java.io.File(path);
        canonical=char(file.getCanonicalPath());
        same=strcmp(path,canonical);
        if ispc,same=strcmpi(path,canonical);end
        assert(same && ~java.nio.file.Files.isSymbolicLink(file.toPath()), ...
            'Music2:ZipLink','A link was found in the results. Cannot archive %s.',path);
        if item.isdir
            folders{end+1}=path; %#ok<AGROW>
        else
            assert(file.isFile() && file.canRead(),'Music2:ZipInput','Cannot read %s.',path);
            name=fullfile(runName,path(numel(root)+2:end));
            assert(~contains(name,{'*','?'}),'Music2:ZipName','Unexpected wildcard in %s.',name);
            relative{end+1,1}=name; %#ok<AGROW>
            bytes(end+1,1)=item.bytes; %#ok<AGROW>
            mtime(end+1,1)=item.datenum; %#ok<AGROW>
        end
    end
end
[relative,order]=sort(relative);
bytes=bytes(order);mtime=mtime(order);
end

function music2_verify_zip(path,relative,bytes)
% Verify the central directory against every original file. Read the
% compressed payloads as streams so large runs need no extraction folder.
expected=strrep(relative,filesep,'/');
index=containers.Map(expected,num2cell((1:numel(expected))'));
seen=false(numel(bytes),1);
central=java.util.zip.ZipFile(path);
closeCentral=onCleanup(@()central.close()); %#ok<NASGU>
input=java.io.BufferedInputStream(java.io.FileInputStream(path),131072);
stream=java.util.zip.ZipInputStream(input);
closeStream=onCleanup(@()stream.close()); %#ok<NASGU>
nEntries=0;
while true
    entry=stream.getNextEntry();
    if isempty(entry),break;end
    nEntries=nEntries+1;
    % closeEntry drains the compressed data and verifies its CRC.
    stream.closeEntry();
    if entry.isDirectory(),continue;end
    name=strrep(char(entry.getName()),'\','/');
    assert(isKey(index,name),'Music2:ZipPayload','Unexpected ZIP payload %s.',name);
    j=index(name);
    stored=central.getEntry(char(entry.getName()));
    assert(~seen(j) && ~isempty(stored) && double(entry.getSize())==bytes(j) && ...
        double(stored.getSize())==bytes(j) && entry.getCrc()==stored.getCrc(), ...
        'Music2:ZipPayload','Unreadable ZIP payload %s.',name);
    seen(j)=true;
end
assert(all(seen) && nEntries==double(central.size()),'Music2:ZipPayload', ...
    'Could not verify every archived file.');
end

function music2_remove_zip_stage(path)
if isfile(path),delete(path);end
end

function music2_test_zip()
% Synthetic nested files, duplicate basenames, an empty file and a sibling
% that must stay out of the archive. Repeat to test non-destructive naming.
work=tempname;mkdir(work);
cleanup=onCleanup(@()rmdir(work,'s')); %#ok<NASGU>
root=fullfile(work,'Music2 test');
mkdir(root);mkdir(fullfile(root,'CHECKPOINTS'));
x=uint8([0 7 19 127 255]);
save(fullfile(root,'CHECKPOINTS','block.mat'),'x');
fid=fopen(fullfile(root,'block.mat'),'wb');fwrite(fid,x,'uint8');fclose(fid);
fid=fopen(fullfile(root,'empty.txt'),'w');fclose(fid);
fid=fopen(fullfile(work,'outside.txt'),'w');fprintf(fid,'outside');fclose(fid);
probe=struct('update',@(~)[]);
a=music2_zip_results(root,probe);
b=music2_zip_results(root,probe);
testDir=java.io.File(root);
expected=char(testDir.getCanonicalPath());
assert(strcmp(a,[expected '.zip']) && strcmp(b,[expected '_01.zip']) && isfile(a) && isfile(b));
extract=fullfile(work,'unpacked');mkdir(extract);
unzip(a,extract);
f=dir(fullfile(extract,'**','*'));
assert(sum(~[f.isdir])==3,'The archive should contain exactly three files.');
unpacked=fullfile(extract,'Music2 test');
assert(isfile(fullfile(unpacked,'empty.txt')));
saved=load(fullfile(unpacked,'CHECKPOINTS','block.mat'),'x');
assert(isequal(saved.x,x) && isfile(fullfile(root,'CHECKPOINTS','block.mat')));
fid=fopen(fullfile(unpacked,'block.mat'),'rb');raw=fread(fid,Inf,'*uint8');fclose(fid);
assert(isequal(raw(:),x(:)) && isfile(fullfile(work,'outside.txt')));
end

% MIT License
% 
% Copyright (c) 2026 Korosh Mahmoodi
% 
% Permission is hereby granted, free of charge, to any person obtaining a copy
% of this software and associated documentation files (the "Software"), to deal
% in the Software without restriction, including without limitation the rights
% to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
% copies of the Software, and to permit persons to whom the Software is
% furnished to do so, subject to the following conditions:
% 
% The above copyright notice and this permission notice shall be included in all
% copies or substantial portions of the Software.
% 
% THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
% IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
% FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
% AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
% LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
% OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
% SOFTWARE.
