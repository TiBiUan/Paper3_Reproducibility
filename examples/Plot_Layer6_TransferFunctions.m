%% Plot_Layer6_TransferFunctions
%
% Description
% -----------
%   Illustrate the spectral transfer functions of
%   the five filtering configurations investigated
%   in Layer 6 of Paper 3.
%
%   The transfer functions are computed for one
%   representative participant and resting-state
%   session using the same structural connectivity,
%   harmonic decomposition, spectral preprocessing
%   and calibration procedures as Script_Layer6.
%
%   The two panels correspond to low- and high-pass
%   filtering, respectively.
%
% Inputs
% ------
%   ParticipantIndex : Position of the participant
%                      in the original cohort.
%
%   SessionIndex     : Resting-state session
%                      (1 = REST1, 2 = REST2).
%
%   K                : Target number of retained
%                      harmonics in each direction.
%
% Outputs
% -------
%   Lambda  : Normalized-Laplacian eigenvalues.
%
%   PSD     : Session-specific spectral power.
%
%   H       : Spectral transfer functions.
%             Dimensions:
%             R x Method x Direction x Criterion.
%
%   Details : Filter calibration information.
%
%   Fig     : Handle to the generated figure.
%
%   A vector PDF is exported to the Figures folder.
%
% Notes
% -----
%   This script is an illustrative example and does
%   not perform behavioral prediction or statistical
%   inference.
%
%   The participant and session are explicitly
%   specified to ensure reproducibility.
%
%   The number of retained harmonics is identical
%   for the low- and high-pass examples.
%
% Dependencies
% ------------
%   GSPTB_Paper3Config
%   GSPTB_LoadGeometry
%   GSPTB_LoadPaper3Data
%   GSPTB_LoadStructuralConnectivity
%   GSPTB_ComputeGraphOperator
%   GSPTB_ComputeSortedHarmonics
%   GSPTB_ComputeGraphFourierCoefficients
%   GSPTB_ComputeSpectralFilter
%
% See also
% --------
%   Script_Layer6
%   Script_Figures
%   Paper3_StatisticsLayer6



%% 1. Initialization


%% 1.1. Repository paths

Root = fileparts(fileparts(mfilename('fullpath')));

addpath(genpath(fullfile(Root,'src')));
addpath(fullfile(Root,'config'));
addpath(genpath(fullfile(Root,'external')));

if ~exist('ExampleOpts','var') || isempty(ExampleOpts)
    ExampleOpts = struct();
end

if ~isfield(ExampleOpts,'DataDirLoad')
    ExampleOpts.DataDirLoad = fullfile( ...
        fileparts(Root),'Paper3_Data','Inputs');
end

if ~isfield(ExampleOpts,'FigureDir')
    ExampleOpts.FigureDir = fullfile( ...
        fileparts(Root),'Paper3_NewRun','Figures_Reproduced');
end

DataDirLoad = ExampleOpts.DataDirLoad;

FigureDir = ExampleOpts.FigureDir;

assert(isfolder(DataDirLoad), ...
    'Input data directory not found: %s',DataDirLoad);

if ~exist(FigureDir,'dir')
    mkdir(FigureDir);
end


%% 1.2. Representative participant and session

ParticipantIndex = 1;

SessionIndex = 1;

K = 10;

validateattributes(ParticipantIndex,{'numeric'}, ...
    {'scalar','integer','positive','finite'});

validateattributes(SessionIndex,{'numeric'}, ...
    {'scalar','integer','>=',1,'<=',2});

validateattributes(K,{'numeric'}, ...
    {'scalar','integer','positive','finite'});



%% 2. Analysis configuration and data loading


%% 2.1. Analysis configuration

Cfg = GSPTB_Paper3Config();

Cfg.Atlas.Scale = 3;

Cfg.Atlas.IsCortexOnly = true;

Cfg.Atlas.RegionIndices = [];

% Restrict the analysis to the selected participant.

Cfg.Data.ToLoad = ParticipantIndex;

% Family information is not required for this
% illustrative, participant-specific analysis.

Cfg.Data.UseFamilyStructure = false;


%% 2.2. Load geometry and participant data

[Geometry,Cfg] = GSPTB_LoadGeometry(Cfg,DataDirLoad);

Data = GSPTB_LoadPaper3Data(Cfg,DataDirLoad);

R = Data.NumRegions;

assert(Data.NumSubjects==1, ...
    'Expected a single participant.');

assert(K<R, ...
    'K must be smaller than the number of regions.');

SubjectIndex = Data.SubjectIndices(1);

SessionName = Cfg.Tasks.Names{SessionIndex};

fprintf('Participant: %d (HCP %d)\n', ...
    ParticipantIndex,SubjectIndex);

fprintf('Session: %s\n',SessionName);

fprintf('Number of regions: %d\n',R);

fprintf('Target retained harmonics: %d\n',K);


%% 2.3. Structural connectivity

Adj = GSPTB_LoadStructuralConnectivity( ...
    Cfg,Data,DataDirLoad,'NormalizedFiberDensity');

A = double(Adj{1});



%% 3. Connectome harmonics and eigenvalues


%% 3.1. Normalized graph Laplacian

[G,Info] = GSPTB_ComputeGraphOperator( ...
    A,'normalized',0);


%% 3.2. Harmonic decomposition

U = GSPTB_ComputeSortedHarmonics( ...
    G,Info.Order);


%% 3.3. Eigenvalues

% Compute Rayleigh quotients in the order of
% the stored harmonics, as in Script_Layer6.

Lambda = real(sum(U.*(G*U),1))';

Residual = norm( ...
    G*U-U.*Lambda','fro') / ...
    max(1,norm(G,'fro'));

assert(Residual<1e-6, ...
    'Harmonic/operator mismatch: %.3e.',Residual);

assert(all(diff(Lambda)>=-1e-8), ...
    'Unsorted eigenvalues.');

assert(min(Lambda)>-1e-8, ...
    'Unexpected negative eigenvalues.');

% Clip small negative numerical residuals.

Lambda = max(Lambda,0);



%% 4. Session-specific spectral power


%% 4.1. Functional time courses and motion

VariableName = ['X_',SessionName];

X = Data.(VariableName){1};

RunIndices = (SessionIndex-1)*2+(1:2);

FD = Data.FramewiseDisplacement(:,1,RunIndices);


%% 4.2. Graph Fourier coefficients

% Scrub and concatenate the two acquisitions,
% then project onto individualized harmonics.

XHat = GSPTB_ComputeGraphFourierCoefficients( ...
    U,X,FD,Cfg.Data.ScrubbingThreshold);


%% 4.3. Spectral power

% Preserve the historical unnormalized sum
% of squared centered Fourier coefficients.

XHatCentered = XHat-mean(XHat,1);

PSD = sum(XHatCentered.^2,1)';

assert(all(isfinite(PSD)) && ...
    all(PSD>=0) && sum(PSD)>0, ...
    'Invalid spectral power.');

% Reproduce the precision of the PSD cache used
% in Script_Layer6 before filter calibration.

PSD = double(single(PSD));

Lambda = double(Lambda(:));

PSD = double(PSD(:));

assert(numel(Lambda)==R && numel(PSD)==R, ...
    'Inconsistent spectral dimensions.');

assert(all(isfinite(Lambda)) && ...
    all(diff(Lambda)>=-1e-10) && ...
    all(isfinite(PSD)) && ...
    all(PSD>=0) && sum(PSD)>0, ...
    'Invalid Lambda or PSD.');

fprintf('Retained functional volumes: %d\n', ...
    size(XHat,1));

% Release data no longer required.

clear Data Geometry Adj A G Info X FD
clear XHat XHatCentered



%% 5. Spectral filter calibration


%% 5.1. Filter configurations

Methods = {'rectangular','heat','regularized'};

Directions = {'low','high'};

Criteria = {'indices','power'};

CurveNames = { ...
    'Rectangular', ...
    'Heat - indices', ...
    'Heat - power', ...
    'Regularized - indices', ...
    'Regularized - power'};


%% 5.2. Target retained power

TotalPower = sum(PSD);

TargetPowerLow = sum(PSD(1:K))/TotalPower;

TargetPowerHigh = ...
    sum(PSD(R-K+1:R))/TotalPower;

fprintf('Low-pass target power: %.6f\n', ...
    TargetPowerLow);

fprintf('High-pass target power: %.6f\n', ...
    TargetPowerHigh);


%% 5.3. Compute transfer functions

H = nan(R,3,2,2);

Details = cell(3,2,2);

for d = 1:2

    for c = 1:2

        if c == 1

            Target = K;

        elseif d == 1

            Target = TargetPowerLow;

        else

            Target = TargetPowerHigh;
        end

        for m = 1:3

            [h,Info] = GSPTB_ComputeSpectralFilter( ...
                Lambda,Methods{m},Directions{d}, ...
                Criteria{c},Target,PSD);

            H(:,m,d,c) = h;

            Details{m,d,c} = Info;
        end
    end
end



%% 6. Figure generation


%% 6.1. Historical color palette

CM = [ ...
    202, 83, 70; ...
    240,120, 85; ...
     73,139,139; ...
    112,225,161; ...
     46,102,152; ...
     41,157,177; ...
    194,134, 34; ...
    233,182, 94; ...
    128, 87,197; ...
    185,154,205; ...
     76, 79, 84; ...
    200,195,186]/255;

Colors = CM([11,1,2,5,6],:);


%% 6.2. Figure initialization

Fig = figure( ...
    'Color','w', ...
    'Position',[100 100 1100 680]);

T = tiledlayout(Fig,1,2, ...
    'TileSpacing','compact', ...
    'Padding','compact');


%% 6.3. Low- and high-pass transfer functions

% Each row specifies the method and criterion
% indices of one displayed transfer function.

PlotIndices = [ ...
    1,1; ...
    2,1; ...
    2,2; ...
    3,1; ...
    3,2];

for d = 1:2

    ax = nexttile(T,d);

    hold(ax,'on');

    for c = 1:size(PlotIndices,1)

        m = PlotIndices(c,1);

        CriterionIndex = PlotIndices(c,2);

        plot(ax,1:R,H(:,m,d,CriterionIndex), ...
            'Color',Colors(c,:), ...
            'LineWidth',2, ...
            'DisplayName',CurveNames{c});
    end

    ylim(ax,[-0.03,1.03]);

    xlim(ax,[1,R]);

    grid(ax,'on');

    box(ax,'off');

    set(ax, ...
        'FontName','Arial', ...
        'FontSize',11, ...
        'LineWidth',0.8, ...
        'GridAlpha',0.12);
end



%% 7. Figure export

OutputFile = fullfile(FigureDir, ...
    sprintf( ...
    'Figure6_TransferFunctions_%d_%s_K%d.pdf', ...
    SubjectIndex,SessionName,K));

exportgraphics(Fig,OutputFile, ...
    'ContentType','vector');

fprintf('\nTransfer function figure saved to:\n');

fprintf('%s\n',OutputFile);
