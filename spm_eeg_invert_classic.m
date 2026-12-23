function [D] = spm_eeg_invert_classic(D,val)
% SPM-style ReML source inversion for single-subject, single-modality EEG/MEG.
%
% Estimates cortical source activity using spatial and temporal mode
% reduction, source covariance priors and restricted maximum likelihood
% (ReML). EBBlayer allows covariance between corresponding vertices at
% different cortical depths.
%
% Multiple time windows of interest (WOIs) can be inverted independently.
% When more than one WOI is supplied, windows can be processed in parallel
% and each full window-specific inverse matrix is written to a separate
% v7.3 MAT file to keep client RAM use bounded. The first-window outputs are
% retained in the standard SPM inverse fields for compatibility.
%
% FORMAT
%   D = spm_eeg_invert_classic(D)
%   D = spm_eeg_invert_classic(D,val)
%
% INPUT
%   D   - SPM M/EEG object containing a forward model
%   val - inversion index (default: D.val, or 1 if D.val is unset)
%
% REQUIRED / OPTIONAL INVERSE SETTINGS
%
%   D.inv{val}.inverse:
%
%   modality
%       Modality to invert. This implementation supports one modality only.
%
%   trials
%       Condition/trial types to include in the inversion.
%
%   type
%       Source prior / inversion type:
%
%           'GS'       greedy-search MSP
%           'ARD'      ARD MSP
%           'MSP'      multiple sparse priors
%           'LOR'      LORETA-like model
%           'IID'      minimum-norm / IID model
%           'EBB'      empirical Bayes beamformer
%           'EBBcorr'  EBB with correlated interhemispheric sources
%           'EBBlayer' laminar empirical Bayes beamformer
%
%   woi
%       One or more time windows of interest in milliseconds:
%
%           [start stop]
%
%       or an n_windows x 2 matrix. If empty, the full dataset time range is
%       used.
%
%   lpf
%       Lower frequency bound used to select DCT temporal modes (Hz).
%
%   hpf
%       Upper frequency bound used to select DCT temporal modes (Hz).
%
%   Han
%       Apply Hanning windowing within each WOI.
%
%   Nm
%       Number of spatial/channel modes.
%
%   Nr
%       Maximum/default number of temporal modes.
%
%   Nt
%       Fixed number of temporal modes. If empty, the number is determined
%       from the temporal covariance spectrum.
%
%   Np
%       Number of sparse priors.
%
%   smooth
%       Spatial patch smoothing parameter. EBBlayer uses the resulting
%       patch kernel for scoring and for smoothing the local laminar
%       covariance matrices across cortical columns. Negative values
%       specify a width in mm.
%
%   sdv
%       Standard deviation of the Gaussian temporal correlation kernel.
%
%   QE
%       Sensor-error covariance component.
%
%   Qe0
%       Minimum sensor-noise power relative to signal power.
%
%   A
%       Optional predefined spatial projector.
%
%   Ip
%       Optional source-prior indices.
%
%   SHUFFLELEADS
%       Diagnostic option for permuting lead fields.
%
%
% EBBLAYER SETTINGS
%
%   nlayers
%       Number of reconstructed cortical layers in the multilayer source
%       mesh. Sources must be ordered layer-major, with corresponding
%       cortical columns occupying the same within-layer vertex index.
%
%   EBBlayer_sum_pair_topk
%       Number of highest-scoring SUM layer-pair hypotheses retained
%       independently at each cortical column. Default: 2.
%
%   EBBlayer_sum_pair_compete
%       Experimental build. With family mixing on, the default is true.
%       Keep the same SUM winners and total raw SUM source variance per
%       column. Within each column multiply each retained score v by
%       exp(4*(v-v_max)/(max(I,tiny)*sc)), then renormalize to sum(v).
%       I is the best IND score and sc is the existing sigmoid scale.
%       The factor four converts stored pair scores to IND score units.
%       Applies to the SUM covariance only. False uses the original
%       score-proportional weights. This optional field is read directly
%       from D.inv{val}.inverse and is not required in the batch interface.
%
%   EBBlayer_diff_pair_topk
%       Number of highest-scoring DIFF layer-pair hypotheses retained
%       independently at each cortical column. Default: 2.
%
%   EBBlayer_diff_use_r
%       true (default): optimize the DIFF mixing ratio over negative
%       stationary roots with 1/3 <= r <= 3, retaining only scores that
%       exceed both single-layer endpoint scores. The bounds are eligibility
%       constraints, not additional candidate ratios.
%       false: score the equal-amplitude difference qA-qB (r=1).
%
%   EBBlayer_diff_min_relative_norm
%       Numerical guard on ||gA-r*gB||/max(||gA||,r*||gB||), default 1e-8.
%
%   EBBlayer_mix
%       true (default): use sigmoid-based mixing of the three normalized
%       families at each cortical column. SUM and DIFF gains are computed
%       from the unpenalized pair scores. Each sigmoid has approximately
%       5% suppression at gain 0.05 and 95% suppression at gain 0.2.
%       IND suppression is unchanged; the remaining weight is allocated
%       by a two-family softmax of the unsaturated SUM/DIFF sigmoid logits,
%       using the same sigmoid scale. Absent families receive zero weight.
%       The covariance multipliers sum to one up to floating-point rounding.
%       false: add all three normalized families without local weighting.
%
%   EBBlayer_smooth_pri
%       true (default): average the full local laminar covariance matrices
%       across cortical columns using the middle-layer patch kernel.
%
%   EBBlayer_res_pri
%       Optional lead-field-norm regression on the diagonal of the combined
%       covariance, applied by congruence scaling. Default: false.
%
%   EBBlayer_diag_vertex
%       Optional one-based within-layer cortical-column index for which
%       detailed EBBlayer pair-selection diagnostics are retained.
%
% EBBLAYER MODEL
%
%   EBBlayer constructs three source-covariance families:
%
%       IND
%           Independent single-layer EBB source prior.
%
%       SUM
%           Positive cross-layer covariance. For each layer pair (A,B), the
%           within-pair mixture
%
%               q+(r) = qA + r*qB,  r >= 0
%
%           is optimized continuously. Endpoint optima r=0 and r=Inf are
%           excluded from the SUM family because they are already represented
%           by IND. The highest-scoring genuine interior SUM hypotheses are
%           retained using EBBlayer_sum_pair_topk.
%
%       DIFF
%           Opposite-sign hypothesis q-(r) = qA - r*qB. By default,
%           negative stationary roots are evaluated for 1/3 <= r <= 3
%           and retained only if they beat both single-layer
%           endpoints. With EBBlayer_diff_use_r=false, only r=1 is scored.
%           DIFF has its own independent TOP-K selection.
%
%   Each family is normalized across the cortex by the trace of its
%   projected sensor covariance UL*Qp{i}*UL', when that trace is positive
%   and finite. The normalized families are mixed using column-specific
%   multipliers. By default, each local laminar covariance matrix is then
%   averaged over neighboring cortical columns using the same nonnegative,
%   row-normalized magnitudes of the middle-layer patch weights for every
%   covariance entry. The original signed patches are retained for scoring.
%   This preserves positive semidefiniteness and the column-block structure
%   of the source covariance. The final ReML fits the overall scale of
%   this spatially smoothed prior and the noise component.
%
%
% OUTPUT / STORED INVERSE FIELDS
%
% Standard / first-window compatibility fields:
%
%   inverse.M
%       Reduced MAP source projector for the first WOI.
%
%   inverse.J
%       Conditional source expectation for the first WOI.
%
%   inverse.L
%       Reduced lead field.
%
%   inverse.qC
%       Posterior marginal source variances for the first WOI.
%
%   inverse.qV
%       Temporal covariance for the first WOI.
%
%   inverse.T
%       Temporal projector for the first WOI.
%
%   inverse.U
%       Spatial projector.
%
%   inverse.Is
%       Source indices.
%
%   inverse.It
%       Time indices for the first WOI.
%
%   inverse.Ic
%       Good-channel indices.
%
%   inverse.Nd
%       Number of dipoles/sources.
%
%   inverse.pst
%       Peristimulus times for the first WOI.
%
%   inverse.dct
%       DCT frequencies retained for the first WOI.
%
% Per-window summary fields:
%
%   inverse.F
%       Free energy for each WOI.
%
%   inverse.R2
%       Model variance-accounted-for measure for each WOI.
%
%   inverse.VE
%       Variance-explained measure for each WOI.
%
% Sliding-window storage (when n_windows > 1):
%
%   inverse.It_win
%       One cell per WOI, in the same order as inverse.woi and M_win_files.
%       Each cell holds the exact one-based sample indices used in the fit.
%       The first cell is also available as inverse.It.
%
%   inverse.M_win_files
%       Relative paths to the external window-specific inverse matrices.
%
%   inverse.M_win_storage
%       Storage format identifier ('external_per_window_v7.3').
%
%   inverse.M_win_variable
%       Variable name containing the matrix in each external file
%       ('M_window').
%
%   inverse.M_win_dir
%       Directory containing the external window-specific matrices.
%
% EBBlayer diagnostics:
%
%   inverse.EBBlayer_diag
%       EBBlayer diagnostics for the first WOI.
%
%   inverse.EBBlayer_diag_win
%       EBBlayer diagnostics for every WOI when multiple WOIs are used.
%
% NOTES
%
%   For multiple WOIs, inverse.M contains the first-window operator only.
%   inverse.M_win_files contains the paths of all window-specific operators
%   used to reconstruct the sliding-window source time series.
%
%   Window-specific inverse matrices are stored externally because retaining
%   all full source x spatial-mode matrices in the main MATLAB process can
%   require very large amounts of RAM.
%
% Jose David Lopez, Gareth Barnes, Vladimir Litvak
% Original SPM code Copyright (C) 2008-2022
%
% Modified for laMEG by James J. Bonaiuto
% Decision, Action, and Neural Computation (DANC) team
% Institut des Sciences Cognitives Marc Jeannerod, CNRS
%
% laMEG modifications include parallel sliding-window inversion,
% disk-backed window-specific inverse operators, and EBBlayer.
%__________________________________________________________________________

Nl = length(D);

if Nl>1
    error('function only defined for a single subject');
end

if nargin > 1
    D.val = val;
elseif ~isfield(D, 'val')
    D.val = 1;
end

val=D.val;
inverse = D.inv{val}.inverse;

try, type = inverse.type;   catch, type = 'GS';     end
try, s    = inverse.smooth; catch, s    = 0.6;      end
try, Np   = inverse.Np;     catch, Np   = 256;      end
try, Nr   = inverse.Nr;     catch, Nr   = 16;       end
try, xyz  = inverse.xyz;    catch, xyz  = [0 0 0];  end
try, rad  = inverse.rad;    catch, rad  = 128;      end
try, hpf  = inverse.hpf;    catch, hpf  = 48;       end
try, lpf  = inverse.lpf;    catch, lpf  = 0;        end
try, sdv  = inverse.sdv;    catch, sdv  = 4;        end
try, Han  = inverse.Han;    catch, Han  = 1;        end
try, woi  = inverse.woi;    catch, woi  = [];       end
try, Nm   = inverse.Nm;     catch, Nm   = [];       end
try, Nt   = inverse.Nt;     catch, Nt   = [];       end
try, Ip   = inverse.Ip;     catch, Ip   = [];       end
try, QE    = inverse.QE;     catch,  QE=1;          end
try, Qe0   = inverse.Qe0;     catch, Qe0   = exp(-5);       end
try, inverse.A;     catch, inverse.A   = [];       end
try, SHUFFLELEADS=inverse.SHUFFLELEADS;catch, SHUFFLELEADS=0;end
try, nlayers = inverse.nlayers; catch, nlayers = 1; end

modalities = D.inv{val}.forward.modality;

Nmax  = 16;

fprintf('Checking leadfields')
[L,D] = spm_eeg_lgainmat(D);
Nd=size(L,2);

if ~isempty(Ip)
    Np   = length(Ip);
else
    Ip=ceil([1:Np]*Nd/Np);
end

persistent permind;

rand(2)
if SHUFFLELEADS
    rng('shuffle')
    if isempty(permind)
        permind=randperm(size(L,1));
    end
    L=L(permind,:);
    warning('PERMUTING LEAD FIELDS !');
    permind(1:3)
end

if size(modalities,1)>1
    error('not defined for multiple modalities');
end
if strcmp(modalities,'MEG')
    Ic  = setdiff(...
            union(...
                D.indchantype('MEG'),...
                D.indchantype('MEGPLANAR')...
            ),...
            badchannels(D)...
          );
else
    Ic  = setdiff(D.indchantype(modalities), badchannels(D));
end
Nd    = size(L,2);

fprintf(' - done\n')

% The sign of smooth selects the smoothing method. Negative values specify
% a patch width in millimetres, with the absolute value used for the kernel.
% The signed value is stored in the inverse structure.
smooth_requested = s;
if s>=1
    smoothtype='mesh_smooth';
else
    smoothtype='msp_smooth';
end
if s<0
    smoothtype='mm_smooth';
    s=-s;
end
vert  = D.inv{val}.mesh.tess_mni.vert;
face  = D.inv{val}.mesh.tess_mni.face;
M1.faces=face;
M1.vertices=vert;

switch smoothtype
    case 'mesh_smooth'
        fprintf('Using SPM smoothing for priors:')
        
        Qi    = speye(Nd,Nd);
        [QG]=spm_mesh_smooth(M1,Qi,round(s));
        QG    = QG.*(QG > exp(-8));
        
        QG    = QG*QG;
        disp('Normalising smoother');
        QG=QG./repmat(sum(QG,2),1,size(QG,1));
        
    case 'msp_smooth'
        fprintf('Computing Green function from graph Laplacian to smooth priors:')
        
        A     = spm_mesh_distmtx(struct('vertices',vert,'faces',face),0);
        
        GL    = A - spdiags(sum(A,2),0,Nd,Nd);
        GL    = GL*s/2;
        Qi    = speye(Nd,Nd);
        QG    = sparse(Nd,Nd);
        
        for i = 1:8
            QG = QG + Qi;
            Qi = Qi*GL/i;
        end
        
        QG    = QG.*(QG > exp(-8));
        QG    = QG*QG;
        
    case 'mm_smooth'
        
         kernelname=spm_eeg_smoothmesh_mm(D.inv{val}.mesh.tess_ctx,s);
         asmth=load(kernelname,'QG','M','faces');
         if isfield(asmth, 'M')
             if isa(asmth.M, 'gifti')
                 meshFaces = double(asmth.M.faces);
             else
                 error('M is not a recognized format.');
             end
         elseif isfield(asmth, 'faces')
             meshFaces = double(asmth.faces);
         else
             error('No valid mesh face data found in the smoothing kernel file.');
         end
         if ~isequal(double(meshFaces), double(face))
             error('Smoothing kernel used different mesh');
         end
         QG=asmth.QG;
         clear asmth;
          
end

clear Qi A GL

% EBBlayer patches must be confined to their own cortical layer. The
% diagonal layer blocks must account for every nonzero of the patch kernel.
% Prepare the covariance-averaging kernel once, before the window loop.
K_columns = [];
if strcmp(type, 'EBBlayer')
    validateattributes(nlayers, {'numeric'}, ...
        {'scalar','real','finite','integer','>=',2});
    if size(vert,1) ~= Nd || mod(Nd,nlayers) ~= 0 || ...
            ~isequal(size(QG), [Nd Nd])
        error('EBBlayer requires a layer-major mesh and patch kernel matching the lead field.');
    end
    nVc_kernel = Nd / nlayers;
    nnz_within = 0;
    for layer = 1:nlayers
        idx_kernel = (layer-1)*nVc_kernel + (1:nVc_kernel);
        nnz_within = nnz_within + nnz(QG(idx_kernel,idx_kernel));
    end
    if nnz_within ~= nnz(QG)
        error('EBBlayer patch kernel contains cross-layer connections.');
    end
    K_columns = ebblayer_column_kernel(QG, nVc_kernel, nlayers);
end
fprintf(' - done\n')

fprintf('Optimising and aligning spatial modes ...\n')

if isempty(inverse.A)
    if isempty(Nm)
        [U,ss,vv]    = spm_svd((L*L'),exp(-16));
        A     = U';
        UL    = A*L;
        
    else
        [U,ss,vv]    = spm_svd((L*L'),0);
        if length(ss)<Nm
            disp('number available');
            length(ss)
            error('Not this many spatial modes in lead fields');
        end
        
        ss=ss(1:Nm);
        disp('using preselected number spatial modes !');
        A     = U(:,1:Nm)';
        UL    = A*L;
    end
else
    disp('Using pre-specified spatial modes');
    if isempty(Nm)
        error('Need to specify number of spatial modes if U is prespecified');
    end
    A=inverse.A;
    UL=A*L;
end

Nm    = size(UL,1);

clear ss vv

fprintf('Using %d spatial modes',Nm)

Is    = 1:Nd;
Ns    = length(Is);

% =========================================================================
% Sliding-window inversion
%
% For multiple WOIs, storing every full source reconstruction matrix M in
% memory causes RAM use to scale with the number of windows.  Instead, each
% window-specific M is written immediately to its own v7.3 MAT file and only
% the relative filename is retained in the main inverse structure.
%
% inverse.M stores the first-window operator. inverse.M_win_files indexes
% the disk-backed operators for all windows.
% =========================================================================

if isempty(woi)
    woi = 1000*[min(D.time) max(D.time)];
end

n_woi = size(woi,1);
F  = zeros(1,n_woi);
R2 = zeros(1,n_woi);
VE = zeros(1,n_woi);

% Clear window references and diagnostics from the existing inversion so
% that the stored fields describe the windows and method fitted here.
stale_fields = {'M_win', 'M_win_files', 'M_win_storage', ...
                'M_win_variable', 'M_win_dir', 'It_win', ...
                'EBBlayer_diag', 'EBBlayer_diag_win'};
for stale_idx = 1:numel(stale_fields)
    if isfield(inverse, stale_fields{stale_idx})
        inverse = rmfield(inverse, stale_fields{stale_idx});
    end
end

% Disk-backed storage for window-specific inverse operators.
M_win_files = cell(1,n_woi);
mwin_dir = '';
mwin_dir_name = '';

if n_woi > 1
    [~, data_base, ~] = fileparts(D.fname);
    mwin_dir_name = sprintf('%s_inv%d_Mwin', data_base, val);
    mwin_dir = fullfile(D.path, mwin_dir_name);

    if ~exist(mwin_dir, 'dir')
        [mkdir_ok, mkdir_msg] = mkdir(mwin_dir);
        if ~mkdir_ok
            error('Could not create M_win directory %s: %s', ...
                  mwin_dir, mkdir_msg);
        end
    end

    fprintf('Window-specific inverse matrices will be written to %s\n', ...
            mwin_dir);
end

% Retain the fitted sample indices for every window. Reconstructing them
% later from the millisecond bounds can select different boundary samples.
It_win = cell(1,n_woi);

% Keep the full inverse outputs for the first window only. Store the other
% inverse operators on disk to limit memory use.
J_first_temp   = cell(1,n_woi);
M_first_temp   = cell(1,n_woi);
Cq_first_temp  = cell(1,n_woi);
U_first_temp   = cell(1,n_woi);
V_first_temp   = cell(1,n_woi);
Vq_first_temp  = cell(1,n_woi);
S_first_temp   = cell(1,n_woi);
Ik_first_temp  = cell(1,n_woi);
ID_first_temp  = cell(1,n_woi);
pst_first_temp = cell(1,n_woi);
dct_first_temp = cell(1,n_woi);
EBBlayer_diag_temp = cell(1,n_woi);

if n_woi == 1 || ~spm_get_defaults('use_parfor')
    for w_idx = 1:n_woi
        [F(w_idx), R2(w_idx), VE(w_idx), J_local, M_local, ...
         Cq_local, U_local, V_local, Vq_local, S_local, ...
         It_win{w_idx}, Ik_local, ID_local, pst_local, dct_local, ...
         EBBlayer_diag_temp{w_idx}] = ...
            process_woi(D, val, w_idx, woi, A, UL, QG, Ns, Ip, Np, QE, ...
                        Qe0, type, Nmax, Nt, Nr, Han, lpf, hpf, sdv, Ic, ...
                        vert, nlayers, K_columns);

        if n_woi > 1
            mwin_leaf = sprintf('M_win_%04d.mat', w_idx);
            mwin_full = fullfile(mwin_dir, mwin_leaf);
            save_mwin_matrix(mwin_full, M_local);
            M_win_files{w_idx} = fullfile(mwin_dir_name, mwin_leaf);
        end

        if w_idx == 1
            J_first_temp{w_idx}   = J_local;
            M_first_temp{w_idx}   = M_local;
            Cq_first_temp{w_idx}  = Cq_local;
            U_first_temp{w_idx}   = U_local;
            V_first_temp{w_idx}   = V_local;
            Vq_first_temp{w_idx}  = Vq_local;
            S_first_temp{w_idx}   = S_local;
            Ik_first_temp{w_idx}  = Ik_local;
            ID_first_temp{w_idx}  = ID_local;
            pst_first_temp{w_idx} = pst_local;
            dct_first_temp{w_idx} = dct_local;
        end

        clear J_local M_local Cq_local U_local V_local Vq_local ...
              S_local Ik_local ID_local pst_local dct_local;
    end
else
    % Start a parallel pool when none is active; otherwise use the
    % existing workers.
    if isempty(gcp('nocreate'))
        parpool;
    end

    % Each worker writes its own M file, so the full M matrices never have to
    % accumulate in the MATLAB client.  Unique per-window files also avoid
    % concurrent writes to one HDF5/MAT file.
    parfor w_idx = 1:n_woi
        [F(w_idx), R2(w_idx), VE(w_idx), J_local, M_local, ...
         Cq_local, U_local, V_local, Vq_local, S_local, ...
         It_win{w_idx}, Ik_local, ID_local, pst_local, dct_local, ...
         EBBlayer_diag_temp{w_idx}] = ...
            process_woi(D, val, w_idx, woi, A, UL, QG, Ns, Ip, Np, QE, ...
                        Qe0, type, Nmax, Nt, Nr, Han, lpf, hpf, sdv, Ic, ...
                        vert, nlayers, K_columns);

        if n_woi > 1
            mwin_leaf = sprintf('M_win_%04d.mat', w_idx);
            mwin_full = fullfile(mwin_dir, mwin_leaf);
            save_mwin_matrix(mwin_full, M_local);
            M_win_files{w_idx} = fullfile(mwin_dir_name, mwin_leaf);
        else
            M_win_files{w_idx} = '';
        end

        % The first cell contains the full inverse outputs. Empty cells for
        % subsequent windows keep the parallel output arrays bounded.
        if w_idx == 1
            J_first_temp{w_idx}   = J_local;
            M_first_temp{w_idx}   = M_local;
            Cq_first_temp{w_idx}  = Cq_local;
            U_first_temp{w_idx}   = U_local;
            V_first_temp{w_idx}   = V_local;
            Vq_first_temp{w_idx}  = Vq_local;
            S_first_temp{w_idx}   = S_local;
            Ik_first_temp{w_idx}  = Ik_local;
            ID_first_temp{w_idx}  = ID_local;
            pst_first_temp{w_idx} = pst_local;
            dct_first_temp{w_idx} = dct_local;
        else
            J_first_temp{w_idx}   = [];
            M_first_temp{w_idx}   = [];
            Cq_first_temp{w_idx}  = [];
            U_first_temp{w_idx}   = [];
            V_first_temp{w_idx}   = [];
            Vq_first_temp{w_idx}  = [];
            S_first_temp{w_idx}   = [];
            Ik_first_temp{w_idx}  = [];
            ID_first_temp{w_idx}  = [];
            pst_first_temp{w_idx} = [];
            dct_first_temp{w_idx} = [];
        end
    end
end

% Common first-window SPM inverse fields.
inverse.type   = type;
inverse.smooth = smooth_requested;
inverse.M      = M_first_temp{1};
inverse.J      = J_first_temp{1};
inverse.L      = UL;
inverse.qC     = Cq_first_temp{1};
inverse.tempU  = U_first_temp{1};
inverse.V      = V_first_temp{1};
inverse.qV     = Vq_first_temp{1};
inverse.T      = S_first_temp{1};
inverse.U      = {A};
inverse.Is     = Is;
inverse.It     = It_win{1};
inverse.Ik     = Ik_first_temp{1};
try
    inverse.Ic{1} = Ic;
catch
    inverse.Ic = Ic;
end
inverse.Nd     = Nd;
inverse.pst    = pst_first_temp{1};
inverse.dct    = dct_first_temp{1};
inverse.ID     = ID_first_temp{1};

% Small per-window outputs remain in the main SPM file.
inverse.F  = F;
inverse.R2 = R2;
inverse.VE = R2 .* VE;

% Store external M references rather than the matrices themselves.
if n_woi > 1
    inverse.It_win = It_win;
    inverse.M_win_files = M_win_files;
    inverse.M_win_storage = 'external_per_window_v7.3';
    inverse.M_win_variable = 'M_window';
    inverse.M_win_dir = mwin_dir_name;
end

if strcmp(type, 'EBBlayer')
    inverse.EBBlayer_diag = EBBlayer_diag_temp{1};
    if n_woi > 1
        inverse.EBBlayer_diag_win = EBBlayer_diag_temp;
    end
end

inverse.woi    = woi;
inverse.Ip     = Ip;
inverse.modality = modalities;

D.inv{val}.inverse = inverse;
D.inv{val}.method  = 'Imaging';

if ~spm('CmdLine')
    spm_eeg_invert_display(D);
    drawnow
end

end

function [F_out, R2_out, VE_out, J_out, M_out, Cq_out, U_out, V_out, Vq_out, ...
          S_out, It_out, Ik_out, ID_out, pst_out, dct_out, EBBlayer_diag_out] = ...
    process_woi(D, val, w_idx, woi, A, UL, QG, Ns, Ip, Np, QE, Qe0, ...
                type, Nmax, Nt, Nr, Han, lpf, hpf, sdv, Ic, vert, nlayers, K_columns)

% Select the time interval for this independent inversion.
w = woi(w_idx,:);

if ~isempty(Ip)
    Np = length(Ip);
else
    Ip = ceil([1:Np]*Ns/Np);
end

EBBlayer_diag_out = struct();

% =========================================================================
% Optional EBBlayer pair-score diagnostic vertex
% =========================================================================
EBBlayer_diag_vertex = [];

if strcmp(type, 'EBBlayer')
    try
        EBBlayer_diag_vertex = D.inv{val}.inverse.EBBlayer_diag_vertex;
    catch
        EBBlayer_diag_vertex = [];
    end

    if ~isempty(EBBlayer_diag_vertex)
        if ~isscalar(EBBlayer_diag_vertex) || ...
                ~isfinite(EBBlayer_diag_vertex) || ...
                EBBlayer_diag_vertex < 1 || ...
                EBBlayer_diag_vertex ~= round(EBBlayer_diag_vertex)
            error( ...
                ['EBBlayer_diag_vertex must be a positive one-based ' ...
                 'within-layer vertex index.'] ...
            );
        end
        EBBlayer_diag_vertex = double(EBBlayer_diag_vertex);
    end
end

% =========================================================================
% EBBlayer pair-selection parameters
%
% SUM and DIFF hypotheses are ranked and selected independently within
% each cortical column.
%
%   EBBlayer_sum_pair_topk
%       Number of highest-scoring genuine interior SUM hypotheses retained
%       per cortical column.
%
%   EBBlayer_diff_pair_topk
%       Number of highest-scoring DIFF hypotheses retained per cortical
%       column.
%
% Setting K equal to the total number of layer pairs is equivalent to keeping
% all eligible pair hypotheses.
%
% SUM within-pair mixing is always optimized continuously over
%
%       q+(r) = qA + r*qB,   r >= 0,
%
% with endpoint optima (r=0 or r=Inf) excluded because they are single-layer
% hypotheses already represented by IND.
%
% DIFF uses bounded stationary-root optimization or fixed r=1 scoring.
% =========================================================================
EBBlayer_sum_pair_topk  = 2;
EBBlayer_diff_pair_topk = 2;

% Reference DIFF ratio bounds (fixed, not additional candidate ratios).
EBBlayer_diff_r_lo = 1/3;
EBBlayer_diff_r_hi = 3;

% DIFF scoring forms qA-r*qB in reduced sensor space before quadratic
% products, avoiding cancellation in differences of Gram-matrix entries.
EBBlayer_diff_min_relative_norm = 1e-8;

if strcmp(type, 'EBBlayer')
    try
        EBBlayer_sum_pair_topk = D.inv{val}.inverse.EBBlayer_sum_pair_topk;
    catch
        EBBlayer_sum_pair_topk = 2;
    end

    try
        EBBlayer_diff_pair_topk = D.inv{val}.inverse.EBBlayer_diff_pair_topk;
    catch
        EBBlayer_diff_pair_topk = 2;
    end

    try
        EBBlayer_diff_min_relative_norm = ...
            D.inv{val}.inverse.EBBlayer_diff_min_relative_norm;
    catch
        EBBlayer_diff_min_relative_norm = 1e-8;
    end

    try, 
        EBBlayer_diff_use_r = D.inv{val}.inverse.EBBlayer_diff_use_r;   
    catch, 
        EBBlayer_diff_use_r   = true;  
    end  % false = fixed r = 1

    try, 
        EBBlayer_mix = D.inv{val}.inverse.EBBlayer_mix;
    catch, 
        EBBlayer_mix = true; 
    end % mix normalized families at each column; false adds all three

    try, 
        EBBlayer_smooth_pri = D.inv{val}.inverse.EBBlayer_smooth_pri; 
    catch, 
        EBBlayer_smooth_pri = true; 
    end % average the local laminar covariance matrices across cortical columns

    try, 
        EBBlayer_res_pri = D.inv{val}.inverse.EBBlayer_res_pri; 
    catch, 
        EBBlayer_res_pri = false;
    end % optional regression on the combined source covariance
    
    try, 
        EBBlayer_alpha_T95 = D.inv{val}.inverse.EBBlayer_alpha_T95; 
    catch, 
        EBBlayer_alpha_T95 = 0.05; 
    end % relative margin below which IND is still favored over SUM

    try, EBBlayer_alpha_T99 = D.inv{val}.inverse.EBBlayer_alpha_T99; 
    catch, 
        EBBlayer_alpha_T99 = 0.2; 
    end 

    EBBlayer_sum_pair_compete = true;
    if isfield(D.inv{val}.inverse,'EBBlayer_sum_pair_compete')
        opt = D.inv{val}.inverse.EBBlayer_sum_pair_compete;
        if ~(isnumeric(opt) || islogical(opt)) || ~isreal(opt) || ...
                ~isscalar(opt) || ~(opt == 0 || opt == 1)
            error('EBBlayer_sum_pair_compete must be true or false.');
        end
        EBBlayer_sum_pair_compete = logical(opt);
    end

    % Both DIFF paths evaluate differences directly in sensor space.

    if ~isnumeric(EBBlayer_diff_min_relative_norm) || ...
            ~isscalar(EBBlayer_diff_min_relative_norm) || ...
            ~isfinite(EBBlayer_diff_min_relative_norm) || ...
            EBBlayer_diff_min_relative_norm < 0
        error('EBBlayer_diff_min_relative_norm must be finite and nonnegative.');
    end

    if ~isscalar(EBBlayer_sum_pair_topk) || ...
            ~isfinite(EBBlayer_sum_pair_topk) || ...
            EBBlayer_sum_pair_topk < 1 || ...
            EBBlayer_sum_pair_topk ~= round(EBBlayer_sum_pair_topk)
        error('EBBlayer_sum_pair_topk must be a positive integer.');
    end
    EBBlayer_sum_pair_topk = double(EBBlayer_sum_pair_topk);

    if ~isscalar(EBBlayer_diff_pair_topk) || ...
            ~isfinite(EBBlayer_diff_pair_topk) || ...
            EBBlayer_diff_pair_topk < 1 || ...
            EBBlayer_diff_pair_topk ~= round(EBBlayer_diff_pair_topk)
        error('EBBlayer_diff_pair_topk must be a positive integer.');
    end
    EBBlayer_diff_pair_topk = double(EBBlayer_diff_pair_topk);
end

AY    = {};
AYYA  = 0;

% Convert the time window in milliseconds to sample indices.
It = (w/1000 - D.timeonset)*D.fsample + 1;
It = max(1,It(1)):min(It(end), length(D.time));
It = fix(It);
disp(sprintf('Number of samples %d',length(It)));

pst = 1000*D.time;
pst = pst(It);
dur = (pst(end) - pst(1))/1000;
dct = (It - It(1))/2/dur;
Nb  = length(It);

% Gaussian temporal correlation kernel and temporal covariance.
K   = exp(-(pst - pst(1)).^2/(2*sdv^2));
K   = toeplitz(K);
qV  = sparse(K*K');

% Discrete cosine basis restricted to the specified frequency interval.
T   = spm_dctmtx(Nb,Nb);

j   = find((dct >= lpf) & (dct <= hpf));
T   = T(:,j);
dct = dct(j);

if Han
    W = sparse(1:Nb,1:Nb,spm_hanning(Nb));
else
    W = 1;
end

try
    trial = D.inv{D.val}.inverse.trials;
catch
    trial = D.condlist;
end
Ntrialtypes = length(trial);

% Average the temporal scatter matrices across good trials. The leading
% modes of the tapered, frequency-restricted scatter define the temporal
% basis for the window.
YY = 0;
N  = 0;

badtrialind = D.badtrials;
Ik = [];
for j = 1:Ntrialtypes
    c = D.indtrial(trial{j});
    [c1,ib] = intersect(c,badtrialind);
    c = c(setxor(1:length(c),ib));
    Ik = [Ik c];
    Nk = length(c);
    for k = 1:Nk
        Y = A*D(Ic,It,c(k));
        YY = YY + Y'*Y;
        N = N + 1;
    end
end
YY = YY./N;

YY = W'*YY*W;
YTY = T'*YY*T;

if isempty(Nt)
    [U, E] = spm_svd(YTY,exp(-8));
    if isempty(U)
        warning('nothing found using spm svd, using svd');
        [U E] = svd(YTY);
    end
    E = diag(E)/trace(YTY);
    Nr = min(length(E),Nmax);
    Nr = max(Nr,1);
else
    [U, E] = svd(YTY);
    E = diag(E)/trace(YTY);
    disp('Fixed number of temporal modes');
    Nr = Nt;
end

V = U(:,1:Nr);
VE_out = sum(E(1:Nr));

fprintf('Using %i temporal modes, ',Nr)
fprintf('accounting for %0.2f percent average variance\n',full(100*VE_out))

% Temporal projector in sample coordinates and the corresponding
% temporal covariance expression in the retained subspace.
S = T*V;
Vq = S*pinv(S'*qV*S)*S';

% Project each trial into the spatial and temporal bases. AYYA is the
% unnormalized sensor scatter matrix (sum of outer products), Nn counts
% the projected observations, and UY contains condition-wise sums.
AYYA = 0;
Nn = 0;
AY = {};

for j = 1:Ntrialtypes
    UY{j} = sparse(0);
    c = D.indtrial(trial{j});
    [c1,ib] = intersect(c,badtrialind);
    c = c(setxor(1:length(c),ib));
    Nk = length(c);
    
    for k = 1:Nk
        Y = D(Ic,It,c(k))*S;
        Y = A*Y;
        
        Nn = Nn + Nr;
        
        YY = Y*Y';
        
        UY{j} = UY{j} + Y;
        
        AY{end + 1} = Y;
        AYYA = AYYA + YY;
    end
end

AY = spm_cat(AY);

ID = spm_data_id(AY);

% Project the noise covariance into spatial-mode space. Q0 sets the
% minimum noise covariance relative to the average observed power.
AQeA = A*QE*A';
Qe{1} = AQeA/(trace(AQeA));

Q0 = Qe0*trace(AYYA)*Qe{1}./sum(Nn);

switch(type)
    case {'MSP','GS','ARD'}
        Qp = {};
        LQpL = {};
        for i = 1:Np
            q = QG(:,Ip(i));
            Qp{end + 1}.q = q;
            LQpL{end + 1}.q = UL*q;
        end
        
    case {'EBB'}
        disp('NB smooth EBB algorithm !');
        InvCov = spm_inv(AYYA);
        allsource = sparse(Ns,1);
        Sourcepower = sparse(Ns,1);
        for bk = 1:Ns
            q = QG(:,bk);
            
            smthlead = UL*q;
            if ~all(smthlead==0)
                normpower = 1/(smthlead'*smthlead);
                Sourcepower(bk) = 1/(smthlead'*InvCov*smthlead);
                allsource(bk) = Sourcepower(bk)./normpower;
            end
        end
        allsource = allsource/max(allsource);
        
        Qp{1} = diag(allsource);
        LQpL{1} = UL*diag(allsource)*UL';
    
    case {'EBBcorr'}
        disp('NB smooth correlated source EBB algorithm !');
        InvCov = spm_inv(AYYA);
        halfNs = ceil(Ns/2);
        allsource = sparse(Ns,1);
        Sourcepower = sparse(Ns,1);
        DualSourcepower = sparse(halfNs,1);
        alldualsource = sparse(Ns,1);
        for bk = 1:Ns
            q = QG(:,bk);
            
            smthlead = UL*q;
            normpower = 1/(smthlead'*smthlead);
            Sourcepower(bk) = 1/(smthlead'*InvCov*smthlead);
            allsource(bk) = Sourcepower(bk)./normpower;
        end
        
        leftbrainind = find(vert(:,1)<0);
        
        for bk = 1:length(vert)
            vertind = bk;
            
            reflectpos = [-vert(vertind,1) vert(vertind,2) vert(vertind,3)];
            d1 = vert - repmat(reflectpos,length(vert),1);
            dist1 = dot(d1',d1');
            [d1,reflectind] = min(dist1);
            q = QG(:,vertind)+QG(:,reflectind);
            smthlead = UL*q;
            normpower = 1/(smthlead'*smthlead);
            DualSourcepower(vertind) = 1/(smthlead'*InvCov*smthlead);
            alldualsource(vertind) = alldualsource(vertind)+DualSourcepower(vertind)./(normpower*4);
            alldualsource(reflectind) = alldualsource(reflectind)+DualSourcepower(vertind)./(normpower*4);
        end
        
        allsource = allsource+alldualsource;
        allsource = allsource/max(allsource);
        
        Qp{1} = diag(allsource);
        LQpL{1} = UL*diag(allsource)*UL';
      
    case {'EBBlayer'}

        disp('NB full-covariance laminar EBB algorithm !');

        % Invert the projected sensor scatter matrix for EBB scoring.
        InvCov = spm_inv(AYYA);

        % Minimum positive quadratic form used in score calculations.
        tiny = 1e-30;

        % The layer-major mesh contains nVc corresponding cortical columns
        % in each layer; its source count matches the lead-field columns.
        validateattributes(nlayers, {'numeric'}, ...
            {'scalar','real','finite','integer','>=',2});
        if size(vert,1) ~= Ns || mod(Ns,nlayers) ~= 0
            error('EBBlayer requires a layer-major mesh matching the lead field.');
        end
        nVc = Ns / nlayers;
        fprintf('%d layers, %d vertices per layer\n', nlayers, nVc);

        % 1) Independent component
        % Standard smooth EBB prior.
        ind_source = sparse(Ns,1);

        % Score each source vertex using its smoothed patch lead field.
        for bk = 1:Ns
            % QG(:,bk) describes the spatial patch centered at source bk.
            % On a mesh without cross-layer edges the patch lies within
            % one layer. UL*q gives its reduced sensor lead field.
            q = QG(:,bk);
            smthlead = UL * q;
            
            % EBB score = ||g||^2 / (g' * InvCov * g). The norm factor
            % makes the score invariant to scaling of the patch field.
            den = smthlead' * smthlead;
            if ~(isfinite(den) && den > tiny)
                continue;
            end
            num = smthlead' * InvCov * smthlead;
            if ~(isfinite(num) && num > tiny)
                continue;
            end
            normpower = 1 / den;
            srcpow    = 1 / num;
            score = srcpow / normpower;
            if isfinite(score) && score > 0
                ind_source(bk) = score;
            end
        end

        % 2) Enumerate all possible laminar pairs (55 for 11 layers)
        nPairs = nlayers * (nlayers - 1) / 2;
        layer_pairs = zeros(nPairs,2);
        c = 0;
        for a = 1:nlayers-1
            for b = a+1:nlayers
                c = c + 1;
                layer_pairs(c,:) = [a b];
            end
        end

        % 3) Calculate evidence for each SUM and DIFFERENCE pair
        %
        % SUM:
        %   Optimize the norm-normalized EBB score continuously over the
        %   within-pair mixing weight r:
        %
        %       q+(r) = qa + r*qb,  r >= 0.
        %
        %   For each anatomical pair and cortical column, the score is
        %
        %       S(r) = (q'L'Lq) / (4 q'L'InvCov Lq).
        %
        %   Because this is a two-dimensional generalized Rayleigh quotient,
        %   the stationary condition is quadratic in r. We evaluate all
        %   positive real stationary roots plus the two endpoints r=0 and
        %   r=Inf.
        %
        %   Endpoint optima are retained as diagnostics in pair_sum_raw but
        %   are NOT admitted to the SUM family: they are single-layer
        %   hypotheses already represented by IND. pair_sum therefore
        %   contains only genuine interior SUM evidence.
        %
        % DIFF:
        %   Optimize q- = qa - r*qb using admissible negative stationary
        %   roots of the same quotient; accept only a score exceeding both
        %   single-layer endpoints r=0 and r=Inf. Alternatively score fixed r=1.
        %
        % Dimensions:
        %
        %   cortical column x layer-pair
        pair_sum          = zeros(nVc, nPairs);
        pair_sum_raw      = zeros(nVc, nPairs);
        pair_sum_mixing    = NaN(nVc, nPairs);
        pair_sum_endpoint = true(nVc, nPairs);
        pair_sum_interior = false(nVc, nPairs);
        pair_diff         = zeros(nVc, nPairs);
        % Mixing ratio for DIFF:
        %   fixed mode (EBBlayer_diff_use_r = false): r = 1 everywhere
        %   optimized mode: NaN until an interior optimum is accepted
        if EBBlayer_diff_use_r
            pair_diff_mixing = NaN(nVc, nPairs);
        else
            pair_diff_mixing = ones(nVc, nPairs);
        end
        pair_diff_interior = false(nVc, nPairs);

        % Count anatomical pairs for which at least one evaluated DIFF
        % candidate fails the relative-norm guard. In fixed mode there is
        % only one candidate per pair. In optimized mode there may be more.
        % Retain detailed separation/rejection diagnostics only at the
        % requested column.
        n_diff_numerically_rejected = 0;
        n_diff_columns_with_rejection = 0;
        diff_relative_separation_vertex = [];
        diff_rejected_vertex = [];
        pair_diff_sep = NaN(nVc, nPairs);

        % Numerical tolerance used only to decide whether the quadratic
        % stationary equation has effectively lost its leading term.
        root_tol = 1e-12;

        % Project the patch at each layer of a cortical column. The local
        % nlayers-by-nlayers Gram matrices provide the quadratic forms
        % for scoring and optimizing all layer pairs at that column.
        for bk = 1:nVc

            idx_layers = bk + (0:nlayers-1)*nVc;
            layer_leads = UL * QG(:,idx_layers);

            % For fixed DIFF, score all equal-amplitude differences in
            % sensor space. For optimized DIFF, initialize the diagnostics
            % for evaluation of the negative stationary roots.
            if ~EBBlayer_diff_use_r
                [scores_diff, rel_sep, diff_rejected] = ...
                    spm_ebblayer_diff_scores( ...
                        layer_leads, InvCov, layer_pairs, tiny, ...
                        EBBlayer_diff_min_relative_norm);
                pair_diff(bk,:) = scores_diff;
                pair_diff_sep(bk,:) = rel_sep;
            else
                rel_sep = NaN(1,nPairs);
                diff_rejected = false(1,nPairs);
            end

            G_local = layer_leads' * layer_leads;
            N_local = layer_leads' * InvCov * layer_leads;

            % Remove negligible numerical asymmetry.
            G_local = (G_local + G_local') / 2;
            N_local = (N_local + N_local') / 2;

            % store the layer_leads & whitened one for EBBlayer_
            if ~isempty(EBBlayer_diag_vertex) && bk == EBBlayer_diag_vertex
                EBBlayer_diag_out.layer_leads = layer_leads;       
                EBBlayer_diag_out.lead_G = G_local;
                EBBlayer_diag_out.lead_N = N_local;
            end

            for p = 1:nPairs

                la = layer_pairs(p,1);
                lb = layer_pairs(p,2);

                gaa = G_local(la,la);  
                gab = G_local(la,lb);  
                gbb = G_local(lb,lb);

                naa = N_local(la,la);  
                nab = N_local(la,lb);  
                nbb = N_local(lb,lb);

                % ---------------------------------------------------------
                % Single-layer endpoints, shared by SUM and DIFF.
                %   r = 0   -> layer a alone
                %   r = Inf -> layer b alone
                % ---------------------------------------------------------
                ep_a = 0;
                ep_b = 0;
                if isfinite(gaa) && isfinite(naa) && gaa > tiny && naa > tiny
                    ep_a = gaa / (4*naa);
                end
                if isfinite(gbb) && isfinite(nbb) && gbb > tiny && nbb > tiny
                    ep_b = gbb / (4*nbb);
                end
                ep_best = max(ep_a, ep_b);

                % ---------------------------------------------------------
                % Stationary points of S(c) for q = qa + c*qb:
                %
                %   S(c) = (gaa + 2*c*gab + c^2*gbb) /
                %          (4*(naa + 2*c*nab + c^2*nbb)).
                %
                % dS/dc = 0 reduces to
                %   A2*c^2 + A1*c + A0 = 0
                %
                % c > 0 -> SUM with r = c
                % c < 0 -> DIFF with r = -c
                % ---------------------------------------------------------
                A2 = gbb*nab - gab*nbb;
                A1 = gbb*naa - gaa*nbb;
                A0 = gab*naa - gaa*nab;

                coeff_scale = max(abs([A2 A1 A0]));
                all_roots = [];
                if isfinite(coeff_scale) && coeff_scale > 0
                    coeff_tol = root_tol * coeff_scale;
                    if abs(A2) > coeff_tol
                        disc = A1*A1 - 4*A2*A0;
                        if isfinite(disc) && disc >= 0
                            rd_ = sqrt(disc);
                            all_roots = [(-A1 + rd_)/(2*A2), (-A1 - rd_)/(2*A2)];
                        end
                    elseif abs(A1) > coeff_tol
                        all_roots = -A0 / A1;
                    end
                end
                all_roots   = all_roots(isfinite(all_roots) & all_roots ~= 0);
                sum_roots   =  all_roots(all_roots > 0);    % r = c
                diff_roots  = -all_roots(all_roots < 0);    % r = -c

                % ---------------------------------------------------------
                % SUM: endpoints + positive interior roots
                % ---------------------------------------------------------
                best_sum_val      = ep_a;
                best_sum_mixing   = 0;
                best_sum_endpoint = true;
                if ep_a <= 0, best_sum_mixing = NaN; end

                for r = sum_roots(:)'
                    den = gaa + 2*r*gab + (r^2)*gbb;
                    num = naa + 2*r*nab + (r^2)*nbb;
                    if isfinite(den) && den > tiny && isfinite(num) && num > tiny
                        score = den / (4*num);
                        if isfinite(score) && score > best_sum_val
                            best_sum_val      = score;
                            best_sum_mixing   = r;
                            best_sum_endpoint = false;
                        end
                    end
                end

                if ep_b > best_sum_val
                    best_sum_val      = ep_b;
                    best_sum_mixing   = Inf;
                    best_sum_endpoint = true;
                end

                pair_sum_raw(bk,p)      = best_sum_val;
                pair_sum_mixing(bk,p)   = best_sum_mixing;
                pair_sum_endpoint(bk,p) = best_sum_endpoint;

                if ~best_sum_endpoint && isfinite(best_sum_mixing) && ...
                        best_sum_mixing > 0 && isfinite(best_sum_val) && best_sum_val > 0
                    pair_sum(bk,p)          = best_sum_val;
                    pair_sum_interior(bk,p) = true;
                end

                % ---------------------------------------------------------
                % DIFF (optimized): negative interior roots, 1/3 <= r <= 3.
                % Accepted only if they beat both single-layer endpoints.
                % Scored in sensor space to avoid Gram cancellation.
                % ---------------------------------------------------------
                if EBBlayer_diff_use_r
                    lead_a = layer_leads(:, la);
                    lead_b = layer_leads(:, lb);
                    norm_a = norm(lead_a);
                    norm_b = norm(lead_b);

                    best_diff_val = ep_best;     % must strictly beat endpoints
                    best_diff_r   = NaN;
                    best_sep      = NaN;

                    for r = diff_roots(:)'
                        if r < EBBlayer_diff_r_lo || r > EBBlayer_diff_r_hi
                            continue;
                        end
                        l   = lead_a - r*lead_b;
                        den = l' * l;
                        num = l' * InvCov * l;
                        if ~(isfinite(den) && den > tiny && isfinite(num) && num > tiny)
                            continue;
                        end
                        ref = max(norm_a, r*norm_b);
                        if ~(ref > 0), continue; end
                        sep = sqrt(den) / ref;
                        if sep < EBBlayer_diff_min_relative_norm
                            diff_rejected(p) = true;
                            continue;
                        end
                        score = den / (4*num);
                        if isfinite(score) && score > best_diff_val
                            best_diff_val = score;
                            best_diff_r   = r;
                            best_sep      = sep;
                        end
                    end

                    if isfinite(best_diff_r)
                        pair_diff(bk,p)          = best_diff_val;
                        pair_diff_mixing(bk,p)   = best_diff_r;
                        pair_diff_interior(bk,p) = true;
                        pair_diff_sep(bk,p)      = best_sep;
                        rel_sep(p)               = best_sep;
                    else
                        pair_diff(bk,p)          = 0;
                        pair_diff_mixing(bk,p)   = NaN;   % mirror pair_sum_mixing
                        pair_diff_sep(bk,p)      = NaN;
                    end
                end

            end

            n_diff_numerically_rejected = ...
                n_diff_numerically_rejected + nnz(diff_rejected);
            n_diff_columns_with_rejection = ...
                n_diff_columns_with_rejection + any(diff_rejected);
            if ~isempty(EBBlayer_diag_vertex) && bk == EBBlayer_diag_vertex
                diff_relative_separation_vertex = rel_sep(:);
                diff_rejected_vertex = diff_rejected(:);
            end

        end

        fprintf(['EBBlayer DIFF stable scoring: min relative norm=%.3g; ' ...
                 '%d pairs failed the norm guard for at least one candidate ' ...
                 'across %d columns\n'], ...
            EBBlayer_diff_min_relative_norm, ...
            n_diff_numerically_rejected, ...
            n_diff_columns_with_rejection);

        fprintf( ...
            ['EBBlayer SUM optimisation: continuous interior; ' ...
             'endpoint optima excluded\n'] ...
        );

        fprintf( ...
            ['EBBlayer SUM endpoint optima: %d / %d ' ...
             'vertex-pair hypotheses (%.2f%%)\n'], ...
            nnz(pair_sum_endpoint), ...
            numel(pair_sum_endpoint), ...
            100 * nnz(pair_sum_endpoint) / numel(pair_sum_endpoint) ...
        );

        % =========================================================================
        % Select TOP-K SUM hypotheses independently at each cortical column
        %
        % pair_sum already contains only genuine interior SUM optima.
        % Endpoint solutions are zero and therefore cannot be selected.
        % =========================================================================
        if EBBlayer_sum_pair_topk > nPairs
            error( ...
                ['EBBlayer_sum_pair_topk=%d exceeds the number of possible ' ...
                 'layer pairs (%d).'], ...
                EBBlayer_sum_pair_topk, ...
                nPairs ...
            );
        end

        keep_sum = false(nVc, nPairs);
        for bk = 1:nVc
            scores = pair_sum(bk, :);
            scores(~isfinite(scores)) = 0;

            positive_idx = find(scores > 0);
            if isempty(positive_idx)
                continue;
            end

            [~, local_order] = sort(scores(positive_idx), 'descend');
            n_keep = min(EBBlayer_sum_pair_topk, length(positive_idx));
            chosen = positive_idx(local_order(1:n_keep));
            keep_sum(bk, chosen) = true;
        end

        % Restrict SUM covariance contributions to positive-scoring
        % interior optima.
        keep_sum = keep_sum & pair_sum_interior & (pair_sum > 0);

        n_sum_pairs_kept = sum(any(keep_sum, 1));
        n_sum_pair_entries_kept = nnz(keep_sum);

        fprintf( ...
            ['EBBlayer SUM TOP-K: K=%d, %d pair families active somewhere, ' ...
             '%d vertex-pair entries retained\n'], ...
            EBBlayer_sum_pair_topk, ...
            n_sum_pairs_kept, ...
            n_sum_pair_entries_kept ...
        );

        % =========================================================================
        % Select TOP-K DIFF hypotheses independently at each cortical column
        % =========================================================================
        if EBBlayer_diff_pair_topk > nPairs
            error( ...
                ['EBBlayer_diff_pair_topk=%d exceeds the number of possible ' ...
                 'layer pairs (%d).'], ...
                EBBlayer_diff_pair_topk, ...
                nPairs ...
            );
        end

        keep_diff = false(nVc, nPairs);
        for bk = 1:nVc
            scores = pair_diff(bk, :);
            scores(~isfinite(scores)) = 0;

            positive_idx = find(scores > 0);
            if isempty(positive_idx)
                continue;
            end

            [~, local_order] = sort(scores(positive_idx), 'descend');
            n_keep = min(EBBlayer_diff_pair_topk, length(positive_idx));
            chosen = positive_idx(local_order(1:n_keep));
            keep_diff(bk, chosen) = true;
        end

        % Optimized DIFF contributions require positive-scoring stationary
        % optima that exceed both single-layer endpoint scores.
        if EBBlayer_diff_use_r
            keep_diff = keep_diff & pair_diff_interior & (pair_diff > 0);
        end

        % Count retained pairs involving each layer, averaged over columns.
        part_sum  = zeros(1, nlayers);
        part_diff = zeros(1, nlayers);
        for p = 1:nPairs
            part_sum(layer_pairs(p,:))  = part_sum(layer_pairs(p,:))  + nnz(keep_sum(:,p));
            part_diff(layer_pairs(p,:)) = part_diff(layer_pairs(p,:)) + nnz(keep_diff(:,p));
        end
        EBBlayer_diag_out.layer_participation_sum  = part_sum  / nVc;
        EBBlayer_diag_out.layer_participation_diff = part_diff / nVc;

        n_diff_pairs_kept = sum(any(keep_diff, 1));
        n_diff_pair_entries_kept = nnz(keep_diff);

        fprintf( ...
            ['EBBlayer DIFF TOP-K: K=%d, %d pair families active somewhere, ' ...
             '%d vertex-pair entries retained\n'], ...
            EBBlayer_diff_pair_topk, ...
            n_diff_pairs_kept, ...
            n_diff_pair_entries_kept ...
        );

        % =========================================================================
        % Column-specific mixing of the covariance families
        %
        % Compare the best retained pair scores with the best IND score at
        % each column, before family normalization. Multiplication by four
        % removes the pair-score scaling for the comparison alone.
        %
        % No separation penalty is applied to either family score or gain.
        % Logistic functions convert the unpenalized SUM and DIFF gains into
        % suppression factors. IND retains (1-alpha_s)*(1-alpha_d), exactly
        % as in the reference. The remaining weight is shared by a softmax
        % of the unsaturated SUM/DIFF logits so that family competition
        % persists even when both individual sigmoids saturate.
        % =========================================================================
        c_ind = ones(nVc,1);
        c_s   = ones(nVc,1);
        c_d   = ones(nVc,1);
        % Scalar weights avoid constructing unnecessary identity matrices.
        w_ind  = 1;
        w_sum  = 1;
        w_diff = 1;

        if EBBlayer_mix

            ind_best  = max(reshape(full(ind_source), nVc, nlayers), [], 2);
            sum_best  = 4 * max(pair_sum  .* double(keep_sum),  [], 2);
            diff_best = 4 * max(pair_diff .* double(keep_diff), [], 2);

            gain_s = sum_best  ./ max(ind_best, tiny) - 1;
            gain_d = diff_best ./ max(ind_best, tiny) - 1;

            % Preserve the reference sigmoid-based IND suppression.
            T95 = EBBlayer_alpha_T95; 
            T99 = EBBlayer_alpha_T99;
            validateattributes(T95, {'numeric'}, {'real','finite','scalar'});
            validateattributes(T99, {'numeric'}, {'real','finite','scalar','>',T95});
            mid = (T95 + T99) / 2;
            sc  = (T99 - T95) / 5.89;

            if ~isfinite(sc) || sc <= 0 || ~isfinite(mid)
                error('EBBlayer sigmoid midpoint and scale must be finite with positive scale.');
            end
            alpha_s = 1 ./ (1 + exp(-(gain_s - mid) / sc));
            alpha_d = 1 ./ (1 + exp(-(gain_d - mid) / sc));
            c_ind = (1 - alpha_s) .* (1 - alpha_d);

            % Allocate the correlated weight by direct SUM-versus-DIFF
            % competition, reusing the reference sigmoid scale sc. A softmax
            % of (gain_s-mid)/sc and (gain_d-mid)/sc reduces to a logistic
            % of their difference; the common midpoint cancels.
            % Compute the difference from the original scores to avoid
            % subtracting two separately rounded gains.
            has_s = sum_best > 0;
            has_d = diff_best > 0;
            both = has_s & has_d;
            share_s = double(has_s & ~has_d);
            share_d = double(has_d & ~has_s);
            delta = ((sum_best(both) - diff_best(both)) ./ ...
                max(ind_best(both), tiny)) ./ sc;

            % Stable two-way softmax: exponentiate only nonpositive numbers.
            z = exp(-abs(delta));
            high = 1 ./ (1 + z);
            low = z ./ (1 + z);
            s_wins = delta >= 0;
            p_s = low;
            p_d = high;
            p_s(s_wins) = high(s_wins);
            p_d(s_wins) = low(s_wins);
            share_s(both) = p_s;
            share_d(both) = p_d;

            % If neither family contains an eligible pair, use IND alone.
            c_ind(~(has_s | has_d)) = 1;
            rest = 1 - c_ind;
            c_s = rest .* share_s;
            c_d = rest .* share_d;

            w_ind = spdiags(repmat(c_ind, nlayers, 1), 0, Ns, Ns);
            w_sum = spdiags(repmat(c_s, nlayers, 1), 0, Ns, Ns);
            w_diff = spdiags(repmat(c_d, nlayers, 1), 0, Ns, Ns);

            fprintf(['EBBlayer family mixing: sigmoid IND; competitive SUM/DIFF; ' ...
                'T95=%.3g, T99=%.3g, scale=%.6g\n'], T95, T99, sc);

            EBBlayer_diag_out.mix_gain_sum = gain_s;
            EBBlayer_diag_out.mix_gain_diff = gain_d;
            EBBlayer_diag_out.mix_has_sum = gain_s > 0;
            EBBlayer_diag_out.mix_has_diff = gain_d > 0;
            EBBlayer_diag_out.mix_T = [T95 T99];
            EBBlayer_diag_out.mix_rule = 'sigmoid_ind_pair_logit_softmax';
            EBBlayer_diag_out.mix_competition_scale = sc;
            % Conditional SUM/DIFF shares before multiplying by 1-c_ind.
            EBBlayer_diag_out.mix_pair_share = [share_s share_d];
            EBBlayer_diag_out.mix_coef = [c_ind c_s c_d];        
        end

        EBBlayer_diag_out.mix_enabled = EBBlayer_mix;
        % The raw pair scores above still determine the family gains.
        % Change only the distribution of SUM variance among retained pairs.
        % Trace of a rank-one pair block is 2*v at every ratio. Thus
        % preserving sum(v) preserves local source trace before the family
        % is normalized by its new projected sensor trace.
        sum_prior_weight = pair_sum .* double(keep_sum);
        EBBlayer_diag_out.sum_pair_compete = EBBlayer_mix && EBBlayer_sum_pair_compete;
        EBBlayer_diag_out.sum_pair_rule = 'raw_score';
        if EBBlayer_diag_out.sum_pair_compete
            sum_prior_weight = ebblayer_sum_weights(sum_prior_weight, ind_best, sc, tiny);
            EBBlayer_diag_out.sum_pair_rule = 'score_times_exp_gain_v1';
            % Distinguish the test fit from a cached reference inverse.
            EBBlayer_diag_out.mix_rule = 'sigmoid_ind_pair_logit_softmax_sum_tilt_v1';
            fprintf('EBBlayer within-SUM competition active, scale=%.6g\n', sc);
        end
        EBBlayer_diag_out.n_sum_competing_columns = nnz(sum(keep_sum,2)>1);

        % Record the actual multipliers for either mixing rule.
        fprintf('EBBlayer mean multipliers: IND %.3f, SUM %.3f, DIFF %.3f\n', ...
            mean(c_ind), mean(c_s), mean(c_d));

        % =========================================================================
        % Save pairwise evidence at one diagnostic cortical column
        % =========================================================================
        if ~isempty(EBBlayer_diag_vertex)
            if EBBlayer_diag_vertex < 1 || EBBlayer_diag_vertex > nVc
                error( ...
                    ['EBBlayer_diag_vertex=%d is outside valid range ' ...
                     '1..%d.'], ...
                    EBBlayer_diag_vertex, ...
                    nVc ...
                );
            end
            pair_sum_diag = pair_sum(EBBlayer_diag_vertex, :)';
            pair_sum_raw_diag = pair_sum_raw(EBBlayer_diag_vertex, :)';
            pair_sum_mixing_diag = pair_sum_mixing(EBBlayer_diag_vertex, :)';
            pair_sum_endpoint_diag = pair_sum_endpoint(EBBlayer_diag_vertex, :)';
            pair_sum_interior_diag = pair_sum_interior(EBBlayer_diag_vertex, :)';
            pair_keep_diag = keep_sum(EBBlayer_diag_vertex, :)';
            pair_sum_used_diag = pair_sum_diag .* double(pair_keep_diag);
            pair_sum_mixing_used_diag = pair_sum_mixing_diag;
            pair_sum_mixing_used_diag(~pair_keep_diag) = NaN;
            pair_diff_diag = pair_diff(EBBlayer_diag_vertex, :)';
            pair_keep_diff_diag = keep_diff(EBBlayer_diag_vertex, :)';
            pair_diff_used_diag = pair_diff_diag .* double(pair_keep_diff_diag);

            % Rank post-endpoint-exclusion SUM scores at this cortical column.
            pair_sum_rank_diag = NaN(nPairs,1);
            eligible_sum = find(isfinite(pair_sum_diag) & pair_sum_diag > 0);
            for pp = eligible_sum(:)'
                pair_sum_rank_diag(pp) = ...
                    1 + sum(pair_sum_diag > pair_sum_diag(pp));
            end

            % Rank the positive DIFF scores at the diagnostic column.
            pair_diff_rank_diag = NaN(nPairs,1);
            eligible_diff = find(isfinite(pair_diff_diag) & pair_diff_diag > 0);
            for pp = eligible_diff(:)'
                pair_diff_rank_diag(pp) = ...
                    1 + sum(pair_diff_diag > pair_diff_diag(pp));
            end

            % Preserve the legacy raw selected scores for reproducibility.
            % The new vector contains the coefficients used in Qsum.
            EBBlayer_diag_out.pair_sum_used_vertex = pair_sum_used_diag;
            EBBlayer_diag_out.pair_sum_cov_weight_vertex = ...
                sum_prior_weight(EBBlayer_diag_vertex,:)';
            EBBlayer_diag_out.pair_sum_raw_vertex = pair_sum_raw_diag;
            EBBlayer_diag_out.pair_sum_mixing_vertex = pair_sum_mixing_diag;
            EBBlayer_diag_out.pair_sum_endpoint_vertex = pair_sum_endpoint_diag;
            EBBlayer_diag_out.pair_sum_interior_vertex = pair_sum_interior_diag;
            EBBlayer_diag_out.pair_sum_rank_vertex = pair_sum_rank_diag;
            EBBlayer_diag_out.pair_diff_rank_vertex = pair_diff_rank_diag;
            EBBlayer_diag_out.pair_sum_mixing_used_vertex = ...
                pair_sum_mixing_used_diag;
            % Explicit SUM and DIFF selection masks.
            EBBlayer_diag_out.pair_keep_sum_vertex = pair_keep_diag;
            EBBlayer_diag_out.pair_keep_diff_vertex = pair_keep_diff_diag;
            EBBlayer_diag_out.pair_diff_used_vertex = pair_diff_used_diag;
            EBBlayer_diag_out.pair_diff_relative_separation_vertex = ...
                diff_relative_separation_vertex;
            EBBlayer_diag_out.pair_diff_numerically_rejected_vertex = ...
                diff_rejected_vertex;
            EBBlayer_diag_out.pair_diff_sep_vertex = pair_diff_sep(EBBlayer_diag_vertex,:)';
            EBBlayer_diag_out.n_diff_interior         = nnz(pair_diff_interior);
            EBBlayer_diag_out.diff_interior_columns   = mean(any(pair_diff_interior, 2));
            EBBlayer_diag_out.n_pairs_both_genuine    = nnz(pair_diff_interior & pair_sum_interior);
            EBBlayer_diag_out.diag_vertex = EBBlayer_diag_vertex;

            EBBlayer_diag_out.vx_c_ind = c_ind(EBBlayer_diag_vertex);
            EBBlayer_diag_out.vx_c_sum = c_s(EBBlayer_diag_vertex);
            EBBlayer_diag_out.vx_c_d = c_d(EBBlayer_diag_vertex);
            if EBBlayer_mix
                EBBlayer_diag_out.vx_gain_sum = gain_s(EBBlayer_diag_vertex);
                EBBlayer_diag_out.vx_gain_diff = gain_d(EBBlayer_diag_vertex);
            end

            mx_diff_used = max(pair_diff_used_diag);
            if isfinite(mx_diff_used) && mx_diff_used > 0
                EBBlayer_diag_out.pair_diff_used_vertex_norm = ...
                    pair_diff_used_diag / mx_diff_used;
            else
                EBBlayer_diag_out.pair_diff_used_vertex_norm = ...
                    pair_diff_used_diag;
            end

            EBBlayer_diag_out.layer_pairs = layer_pairs;           
            EBBlayer_diag_out.pair_sum_vertex = pair_sum_diag;
            EBBlayer_diag_out.pair_diff_vertex = pair_diff_diag;

            mx_sum_raw = max(pair_sum_raw_diag);
            if isfinite(mx_sum_raw) && mx_sum_raw > 0
                EBBlayer_diag_out.pair_sum_raw_vertex_norm = ...
                    pair_sum_raw_diag / mx_sum_raw;
            else
                EBBlayer_diag_out.pair_sum_raw_vertex_norm = ...
                    pair_sum_raw_diag;
            end

            % Within-row normalization for ranking/visualization only.
            % pair_sum_vertex is the post-endpoint-exclusion score actually
            % eligible for SUM covariance construction.
            mx_sum = max(pair_sum_diag);
            if isfinite(mx_sum) && mx_sum > 0
                EBBlayer_diag_out.pair_sum_vertex_norm = ...
                    pair_sum_diag / mx_sum;
            else
                EBBlayer_diag_out.pair_sum_vertex_norm = ...
                    pair_sum_diag;
            end

            mx_diff = max(pair_diff_diag);
            if isfinite(mx_diff) && mx_diff > 0
                EBBlayer_diag_out.pair_diff_vertex_norm = ...
                    pair_diff_diag / mx_diff;
            else
                EBBlayer_diag_out.pair_diff_vertex_norm = ...
                    pair_diff_diag;
            end
        end

        % 4) Construct cross-layer covariance matrices
        %
        % For each layer pair a,b:
        % SUM:
        %       weighted rank-1 block using the winning pair-specific mixing weight r
        %
        %       v * c(r)c(r)'
        %
        % where
        %
        %       c(r) = sqrt(2/(1+r^2)) * [1; r]
        %
        % The squared norm is 2 for every ratio, so each rank-1 block
        % contributes total source variance 2*v.
        %
        % DIFFERENCE:
        %       v * c_-(r)c_-(r)', c_-(r) = sqrt(2/(1+r^2)) * [1; -r].
        % The off-diagonal entries are negative; the trace is 2*v.
        %
        % Maximum possible number of non-zero elements:
        % each cortical column has an nlayers x nlayers block in the matrix
        nz_est = nVc * nlayers * nlayers;

        % Initialize sparse matrices
        Qsum  = spalloc(Ns, Ns, nz_est);
        Qdiff = spalloc(Ns, Ns, nz_est);

        % Construct diagonal terms separately.
        % nVc x nlayers
        diag_sum  = zeros(nVc, nlayers);
        diag_diff = zeros(nVc, nlayers);

        % =========================================================================
        % Construct SUM / DIFF covariance matrices from pair scores
        %
        % SUM:
        %
        %   pair_sum contains the continuous interior SUM evidence.
        %   keep_sum(:,p) determines which SUM pairs are retained.
        %
        % DIFF:
        %
        %   pair_diff contains the raw DIFF pair evidence.
        %   keep_diff(:,p) independently determines which DIFF pairs are retained.
        %
        % SUM and DIFF pair selection are independent.
        % =========================================================================

        % For each layer pair
        for p = 1:nPairs

            la = layer_pairs(p,1);
            lb = layer_pairs(p,2);

            % ---------------------------------------------------------------------
            % Indices in the full multilayer covariance matrices
            % ---------------------------------------------------------------------
            ia = (la-1)*nVc + (1:nVc);
            ib = (lb-1)*nVc + (1:nVc);

            % ---------------------------------------------------------------------
            % SUM weights
            %
            % Already masked by TOP-K, with optional within-SUM competition.
            % ---------------------------------------------------------------------
            vs = sum_prior_weight(:, p);

            % ---------------------------------------------------------------------
            % DIFFERENCE weights
            %
            % Use raw DIFF pair evidence, then independently apply the
            % vertex-specific DIFF inclusion mask.
            % ---------------------------------------------------------------------
            vd = pair_diff(:, p);
            vd = vd .* double(keep_diff(:, p));

            % =====================================================================
            % SUM covariance
            %
            % For each cortical column, use the mixing weight that maximised the raw
            % SUM score for this anatomical pair.
            %
            % Normalise the weighted direction so ||c(r)||^2 = 2:
            %
            %   c(r) = sqrt(2/(1+r^2)) * [1; r]
            %
            % The rank-1 block has trace 2*v, independent of r.
            % =====================================================================
            if any(keep_sum(:, p))
                % Evaluate the covariance coefficients only for retained
                % interior optima. Excluded endpoints may have infinite
                % ratios, for which products such as 0*Inf are undefined.
                kept_idx = find(keep_sum(:, p));
                rs = pair_sum_mixing(kept_idx, p);
                vk = vs(kept_idx);

                if any(~isfinite(rs)) || any(rs <= 0)
                    error('Retained SUM pair has invalid interior mixing weight.');
                end

                scale2_kept = 2 ./ (1 + rs.^2);

                sum_aa  = zeros(nVc,1);
                sum_bb  = zeros(nVc,1);
                sum_off = zeros(nVc,1);

                sum_aa(kept_idx) = vk .* scale2_kept;
                sum_bb(kept_idx) = vk .* scale2_kept .* (rs.^2);
                sum_off(kept_idx) = vk .* scale2_kept .* rs;

                Ws_off = spdiags(sum_off, 0, nVc, nVc);

                % Off-diagonal blocks
                Qsum(ia, ib) = Ws_off;
                Qsum(ib, ia) = Ws_off;

                % Diagonal contribution
                diag_sum(:, la) = diag_sum(:, la) + sum_aa;
                diag_sum(:, lb) = diag_sum(:, lb) + sum_bb;
            end

            % =====================================================================
            % DIFFERENCE covariance
            % q- = qa - rqb with 1/3 <= r <= 3 from the accepted stationary
            % root, or r=1 for fixed DIFF.
            % normalized so ||c||^2 = 2, trace 2v, off-diagonal sign negative.
            % =====================================================================
            if any(keep_diff(:, p))
                kd  = find(keep_diff(:, p));
                rdv = pair_diff_mixing(kd, p);
                if any(~isfinite(rdv)) || any(rdv <= 0)
                    error('Retained DIFF pair has invalid mixing weight.');
                end
                vk  = vd(kd);
                sc2 = 2 ./ (1 + rdv.^2);                      % ||c||^2 = 2 for every r
            
                d_aa  = zeros(nVc,1);  d_bb = zeros(nVc,1);  d_off = zeros(nVc,1);
                d_aa(kd)  = vk .* sc2;
                d_bb(kd)  = vk .* sc2 .* (rdv.^2);
                d_off(kd) = vk .* sc2 .* rdv;
            
                Qdiff(ia, ib) = -spdiags(d_off, 0, nVc, nVc);
                Qdiff(ib, ia) = -spdiags(d_off, 0, nVc, nVc);
                diag_diff(:, la) = diag_diff(:, la) + d_aa;
                diag_diff(:, lb) = diag_diff(:, lb) + d_bb;
            end

        end

        clear sum_prior_weight
        % Insert the accumulated diagonal variances into the layer blocks.
        % Each variance is the sum of the retained pair contributions.
        for l = 1:nlayers
            idx = (l-1)*nVc + (1:nVc);
            Qsum(idx,idx) = spdiags(diag_sum(:,l), 0, nVc, nVc);
            Qdiff(idx,idx) = spdiags(diag_diff(:,l), 0, nVc, nVc);
        end

        % Force matrices to be symmetric
        Qsum  = (Qsum  + Qsum')  / 2;
        Qdiff = (Qdiff + Qdiff') / 2;

        % 5) Construct and independently normalize the three families.
        ind_source(~isfinite(ind_source)) = 0;
        Qp = {spdiags(ind_source,0,Ns,Ns), Qsum, Qdiff};

        % The sensor covariance of each family is UL*Qp{i}*UL'. Qp{i}
        % couples layers within columns but not different columns, so the
        % projected covariance is a sum over independent column blocks.
        % Process complete columns in batches to limit intermediate memory.
        LQpL = {zeros(size(UL,1)), zeros(size(UL,1)), zeros(size(UL,1))};
        for first_col = 1:512:nVc
            cols = first_col:min(first_col+511,nVc);
            idx = reshape(cols(:) + (0:nlayers-1)*nVc, 1, []);
            family_leads = UL(:,idx);
            % Spatial covariance model H*Q*H': H=QG maps patch
            % coefficients to physical currents, so the projected
            % covariance uses the spatially extended lead fields.
            % family_leads = UL * QG(:,idx);
            for i = 1:3
                LQpL{i} = LQpL{i} + ...
                    (family_leads * Qp{i}(idx,idx)) * family_leads';
            end
        end
        clear family_leads

        % Normalize each family by its total predicted sensor variance
        % before local mixing. The projected trace includes constructive
        % and destructive summation of the fields from all retained pairs.
        component_trace_raw = zeros(3,1);
        component_trace = zeros(3,1);
        for i = 1:3
            tr = full(trace(LQpL{i}));
            component_trace_raw(i) = tr;
            % tr = full(trace(AYYA)); % common sensor-scatter normalization
            if isfinite(tr) && tr > 0
                Qp{i}   = Qp{i}   / tr;
                LQpL{i} = LQpL{i} / tr;
            end
            component_trace(i) = full(trace(LQpL{i}));
        end

        EBBlayer_diag_out.labels = {'IND'; 'SUM'; 'DIFF'};
        EBBlayer_diag_out.component_trace_raw = component_trace_raw;
        EBBlayer_diag_out.component_trace = component_trace;
        % Normalized sensor covariance shapes before mixing and smoothing.
        EBBlayer_diag_out.LQpL = cellfun(@full, LQpL, 'UniformOutput', false);

        % =========================================================================
        % Local normalized covariance blocks and weights before smoothing
        % =========================================================================
        if strcmp(type, 'EBBlayer') && ~isempty(EBBlayer_diag_vertex)
            diag_idx = EBBlayer_diag_vertex + (0:nlayers-1) * nVc;
            EBBlayer_diag_out.Qind_local = full(Qp{1}(diag_idx,diag_idx));
            EBBlayer_diag_out.Qsum_local = full(Qp{2}(diag_idx,diag_idx));
            EBBlayer_diag_out.Qdiff_local = full(Qp{3}(diag_idx,diag_idx));
            % Local weighted contributions before optional regression
            % and spatial averaging of the combined covariance.
            EBBlayer_diag_out.Qind_weighted_local = ...
                c_ind(EBBlayer_diag_vertex) * EBBlayer_diag_out.Qind_local;
            EBBlayer_diag_out.Qsum_weighted_local = ...
                c_s(EBBlayer_diag_vertex) * EBBlayer_diag_out.Qsum_local;
            EBBlayer_diag_out.Qdiff_weighted_local = ...
                c_d(EBBlayer_diag_vertex) * EBBlayer_diag_out.Qdiff_local;
        end
        
        % Diagnostics
        tr1 = full(sum(spdiags(LQpL{1},0)));
        tr2 = full(sum(spdiags(LQpL{2},0)));
        tr3 = full(sum(spdiags(LQpL{3},0)));

        fprintf('trace(LQpL): ind=%.3g, sum=%.3g, diff=%.3g\n', tr1, tr2, tr3);
        fprintf('nnz(Qp): ind=%d, sum=%d, diff=%d\n', nnz(Qp{1}), nnz(Qp{2}), nnz(Qp{3}));
        
        if strcmp(type, 'EBBlayer')
            % Algorithm provenance and tunable TOP-K parameters.
            EBBlayer_diag_out.sum_pair_topk = EBBlayer_sum_pair_topk;
            EBBlayer_diag_out.diff_pair_topk = EBBlayer_diff_pair_topk;
            EBBlayer_diag_out.diff_score_method = 'stable';
            EBBlayer_diag_out.diff_min_relative_norm = ...
                EBBlayer_diff_min_relative_norm;
            % Counts of pairs with at least one rejected relative-norm
            % candidate and columns containing such pairs.
            EBBlayer_diag_out.n_diff_numerically_rejected = ...
                n_diff_numerically_rejected;
            EBBlayer_diag_out.n_diff_columns_with_rejection = ...
                n_diff_columns_with_rejection;
            EBBlayer_diag_out.sum_pair_optimization = 'continuous_interior';
            EBBlayer_diag_out.sum_endpoint_exclusion = true;

            EBBlayer_diag_out.root_tolerance = root_tol;

            EBBlayer_diag_out.n_sum_endpoint_entries = nnz(pair_sum_endpoint);
            EBBlayer_diag_out.n_sum_interior_entries = nnz(pair_sum_interior);
            EBBlayer_diag_out.n_sum_pairs_kept = n_sum_pairs_kept;
            EBBlayer_diag_out.n_sum_pair_entries_kept = n_sum_pair_entries_kept;
            EBBlayer_diag_out.n_vertices_with_full_sum_topk = ...
                sum(sum(keep_sum, 2) == EBBlayer_sum_pair_topk);

            EBBlayer_diag_out.n_diff_pairs_kept = n_diff_pairs_kept;
            EBBlayer_diag_out.n_diff_pair_entries_kept = n_diff_pair_entries_kept;
            EBBlayer_diag_out.n_vertices_with_full_diff_topk = ...
                sum(sum(keep_diff, 2) == EBBlayer_diff_pair_topk);

            EBBlayer_diag_out.diff_use_r          = EBBlayer_diff_use_r;
            EBBlayer_diag_out.diff_r_bounds       = [EBBlayer_diff_r_lo EBBlayer_diff_r_hi];
            EBBlayer_diag_out.diff_separation_penalty = false;
            EBBlayer_diag_out.smooth_pri          = EBBlayer_smooth_pri;
            EBBlayer_diag_out.diff_frac_r_moved   = mean(abs(pair_diff_mixing(keep_diff) - 1) > 1e-6);   % kept DIFF entries where r != 1
            EBBlayer_diag_out.diff_r_median       = median(pair_diff_mixing(keep_diff));
            if ~isempty(EBBlayer_diag_vertex)
                EBBlayer_diag_out.pair_diff_mixing_vertex = pair_diff_mixing(EBBlayer_diag_vertex,:)';
            end

        end

        % Summary
        % Qp      = source-space covariance hypothesis
        % UL      = source to sensor/spatial-mode mapping
        % LQpL    = predicted sensor covariance from that hypothesis
        % AYYA    = observed sensor covariance
        % ReML    = fits one overall EBBlayer source scale and noise scale
        
    case {'EBBgs'}
        error('EBBgs is not implemented in this classic inversion (legacy YYep path removed).');

    case {'LOR','COH'}
        Qp{1} = speye(Ns,Ns);
        LQpL{1} = UL*UL';
        
        Qp{2} = QG;
        LQpL{2} = UL*Qp{2}*UL';
        
    case {'IID','MMN'}
        Qp{1} = speye(Ns,Ns);
        LQpL{1} = UL*UL';
end

fprintf('Using %d spatial source priors provided\n',length(Qp));

QP = {};
LQP = {};
LQPL = {};

switch(type)
    case {'MSP','GS'}
        Np = length(Qp);
        Q = zeros(Ns,Np);
        for i = 1:Np
            Q(:,i) = Qp{i}.q;
        end
        Q = sparse(Q);
        
        MVB = spm_mvb(AY,UL,[],Q,Qe,16);
        
        Qcp = Q*MVB.cp;
        QP{end + 1} = sum(Qcp.*Q,2);
        LQP{end + 1} = (UL*Qcp)*Q';
        LQPL{end + 1} = LQP{end}*UL';
end

switch(type)
    case {'MSP','ARD'}
        [Cy,h,Ph,F_out] = spm_sp_reml(AYYA,[],[Qe LQpL],Nn);
        
        Ne = length(Qe);
        Np = length(Qp);
        
        hp = h(Ne + (1:Np));
        
        qp = sparse(0);
        for i = 1:Np
            if hp(i) > max(hp)/128
                qp = qp + hp(i)*Qp{i}.q*Qp{i}.q';
            end
        end
        
        QP{end + 1} = diag(qp);
        LQP{end + 1} = UL*qp;
        LQPL{end + 1} = LQP{end}*UL';
end

switch(type)
    case {'IID','MMN','LOR','COH','EBB','EBBcorr'}
        % ReML estimates the covariance-component hyperparameters. Their
        % weighted sum defines the source prior for the final fit.
        [Cy,h,Ph,F_out] = spm_reml_sc( ...
            AYYA, [], [Qe LQpL], Nn, -4, 16, Q0);
        Ne = length(Qe);
        Np = length(Qp);
        hp = h(Ne + (1:Np));
        qp = sparse(Ns, Ns);
        for i = 1:Np
            qp = qp + hp(i) * Qp{i};
        end
        QP{end + 1} = diag(qp);
        LQP{end + 1} = UL * qp;
        LQPL{end + 1} = LQP{end} * UL';

    case {'EBBlayer'}
        % Combine the independently sensor-normalized covariances with
        % their column-specific multipliers. The final ReML fits one
        % overall source scale and one noise scale.
        qp = w_ind * Qp{1} + w_sum * Qp{2} + w_diff * Qp{3};
        clear Qp Qsum Qdiff
        
        % Optional regression of prior marginal variances on lead-field
        % norms within each cortical column. The fitted variance targets
        % are floored and the variance multipliers bounded. A diagonal
        % congruence transform rescales both variances and covariances,
        % preserving positive semidefiniteness.
        EBBlayer_res_floor = 0.05;
        EBBlayer_res_minpts = 3; % minimum non-zero points in a cortical column
        EBBlayer_res_gain_lim = [0.1 10];

        if EBBlayer_res_pri && nlayers > 1

            lf_all = zeros(nVc, nlayers);
            for bk = 1:nVc
                idx = bk + (0:nlayers-1)*nVc;
                lf_all(bk,:) = sqrt(sum(full(UL(:, idx)).^2, 1));
            end
            X = lf_all.';                                      % nlayers x nVc

            d  = full(diag(qp));                          % Ns x 1: total prior variance per source
            Y  = reshape(d, nVc, nlayers).';              % nlayers x nVc
            M_Y  = Y > 0;
            [T_raw, did] = ebb_regress_cols_masked(Y, X, M_Y, EBBlayer_res_minpts);
            T  = max(T_raw, EBBlayer_res_floor * (sum(Y.*M_Y,1) ./ max(sum(M_Y,1),1)));
            g  = ones(size(Y));  sel = M_Y & did;  g(sel) = T(sel) ./ Y(sel);
            g  = min(max(g, EBBlayer_res_gain_lim(1)), EBBlayer_res_gain_lim(2));
            Dg = spdiags(sqrt(reshape(g.', [], 1)), 0, Ns, Ns);
            qp = Dg * qp * Dg;
        end
        EBBlayer_diag_out.res_pri = EBBlayer_res_pri;

        % =========================================================================
        % Spatial averaging of local laminar covariance matrices
        %
        % For cortical column v, let B_v contain its nlayers-by-nlayers
        % source covariance. Use the middle-layer patch kernel K to form
        % B_v^smooth = sum_u K(v,u)*B_u. Every element uses the same kernel,
        % so the local blocks remain positive semidefinite. Covariances
        % between different cortical columns remain zero.
        % =========================================================================
        if EBBlayer_smooth_pri
            qp = ebblayer_smooth_columns(qp, K_columns, nVc, nlayers);
        end

        if ~isempty(EBBlayer_diag_vertex)
            diag_idx = EBBlayer_diag_vertex + (0:nlayers-1)*nVc;
            EBBlayer_diag_out.Qcombined_local = full(qp(diag_idx,diag_idx));
        end

        % Prior marginal variances and sensor-source cross-covariance
        % for the spatially averaged column blocks.
        QP{end + 1} = diag(qp);
        LQP{end + 1} = UL * qp;

        %{
        if ~isempty(EBBlayer_diag_vertex)
            % Local physical source covariance after within-layer spatial
            % spreading and optional patch-coefficient regression, before
            % the fitted global source scale is applied.
            diag_idx = EBBlayer_diag_vertex + (0:nlayers-1)*nVc;
            H_local = QG(diag_idx,:);
            EBBlayer_diag_out.Qcombined_local = full(H_local * qp * H_local');
            clear H_local
        end

        % =========================================================================
        % Within-layer spatial covariance: Qj = QG*qp*QG'.
        % Compute only the quantities required by the final ReML and MAP
        % estimate. QG is block diagonal across layers, and qp is block
        % diagonal across cortical columns in layer-major coordinates.
        % =========================================================================

        % For a physical source in layer l, only patch coefficients in
        % layer l contribute to its marginal variance. Within that layer
        % qp has only diagonal entries. Thus diag(Qj) is obtained from the
        % elementwise squared patch kernel times the patch variances.
        d_patch = full(diag(qp));
        d_source = zeros(Ns,1);
        for layer = 1:nlayers
            idx = (layer-1)*nVc + (1:nVc);
            d_source(idx) = (QG(idx,idx).^2) * d_patch(idx);
        end
        QP{end + 1} = d_source;

        % Sensor-source cross-covariance UL*Qj = (UL*QG)*qp*QG'.
        % Compute a few sensor rows at a time to avoid retaining multiple
        % full sensor-by-source intermediate matrices in each worker.
        LQP{end + 1} = zeros(size(UL));
        for first_mode = 1:16:size(UL,1)
            rows = first_mode:min(first_mode+15,size(UL,1));
            patch_cross = (UL(rows,:) * QG) * qp;
            LQP{end}(rows,:) = (QG * patch_cross')';
        end
        clear patch_cross

        % The final sensor covariance includes spatial and laminar
        % coherency. The unsmoothed UL still maps physical source currents
        % to the sensors, and M estimates those physical currents.
        %}

        % Predicted sensor covariance for the final ReML fit.
        LQPL{end + 1} = LQP{end} * UL';
end

fprintf('Inverting subject 1\n')

Np = length(LQPL);
Ne = length(Qe);

% Sensor covariance components for the final ReML fit: noise followed
% by the projected source covariance component(s).
Q = [{Q0} LQPL];

if rank(AYYA)~=size(A,1)
    warning('AYYA IS RANK DEFICIENT');
end

[Cy,h,Ph,F_out] = spm_reml_sc(AYYA, [], Q, Nn, -4, 16, Q0);

Cp = sparse(0);
LCp = sparse(0);

hp = h(Ne + (1:Np));

if strcmp(type, 'EBBlayer')
    final_hp = full(hp);
    final_hp = final_hp(:);

    EBBlayer_diag_out.hp_final_scale = final_hp;
    EBBlayer_diag_out.final_reml_F = full(F_out);
end

for j = 1:Np
    Cp = Cp + hp(j) * QP{j};
    LCp = LCp + hp(j) * LQP{j};
end

% MAP source operator and posterior marginal source variances.
% LCp is the scaled sensor-source cross-covariance; Cy is the fitted
% total sensor covariance. Cq is the diagonal of the posterior covariance.
M = LCp'/Cy;

Cq = Cp - sum(LCp.*M')';

SSR = 0;
SST = 0;
J = {};

for j = 1:Ntrialtypes
    J{j} = M*UY{j};
    
    SSR = SSR + sum(var((UY{j} - UL*J{j})));
    SST = SST + sum(var(UY{j}));
end

R2_out = 100*(SST - SSR)/SST;
fprintf('Percent variance explained %.2f (%.2f)\n',full(R2_out),full(R2_out*VE_out));

% Return the window-specific estimates, bases, indices and fit metrics.
J_out = J;
M_out = M;
Cq_out = Cq;
U_out = U;
V_out = V;
Vq_out = Vq;
S_out = S;
It_out = It;
Ik_out = Ik;
ID_out = ID;
pst_out = pst;
dct_out = dct;
end

% =========================================================================
% Save one window-specific inverse operator.
% =========================================================================
function save_mwin_matrix(fname, M_window)

save(fname, 'M_window', '-v7.3');

end

function W = ebblayer_sum_weights(W, best_ind, sc, tiny)
% W contains finite positive retained SUM scores and zeros elsewhere.
% Singleton/empty rows pass through exactly. Center before exponentiating:
% the best retained score always receives factor 1. No positive exponents.
active = find(sum(W > 0, 2) > 1);
if isempty(active)
    return;
end
V = W(active,:);
top = max(V, [], 2);
total = sum(V, 2);
denom = max(best_ind(active), tiny);
delta = (bsxfun(@rdivide, bsxfun(@minus,V,top), denom) .* 4) ./ sc;
if any(~isfinite(total)) || any(~isfinite(denom)) || any(isnan(delta(:)))
    error('Invalid SUM pair scores or scale in EBBlayer.');
end
% Scaling by top cancels on normalization and keeps the row sum >= 1.
relative = bsxfun(@rdivide, V, top) .* exp(delta);
W(active,:) = bsxfun(@times, relative, total ./ sum(relative,2));
end

function K = ebblayer_column_kernel(QG, nVc, nlayers)
% Convert the existing middle-surface patches into convex averaging weights.
% QG(:,v) is the patch centered at v, so transpose to use that patch in
% row v. Patch coefficients may be signed; averaging covariance matrices
% requires nonnegative weights, so use their magnitudes. Do not modify QG,
% which is still used in its original form for EBB hypothesis scoring.

mid_layer = ceil(nlayers/2);
idx_mid = (mid_layer-1)*nVc + (1:nVc);
G = QG(idx_mid,idx_mid);
k_values = nonzeros(G);
if ~isreal(G) || any(~isfinite(k_values))
    error(['EBBlayer middle-layer patch kernel is complex or contains %d ' ...
           'nonfinite entries. Check or regenerate the cached patch kernel.'], ...
          nnz(~isfinite(k_values)));
end
n_negative = nnz(k_values < 0);
clear k_values
K = abs(G).';
clear G

row_sum = full(sum(K,2));
if any(~isfinite(row_sum))
    error('EBBlayer covariance-averaging kernel has nonfinite row sums.');
end

% An empty patch cannot average its neighbours. Use the original local
% block at that column rather than setting its covariance to zero.
empty_rows = row_sum == 0;
if any(empty_rows)
    K = K + spdiags(double(empty_rows),0,nVc,nVc);
    row_sum(empty_rows) = 1;
end
K = spdiags(1./row_sum,0,nVc,nVc) * K;
fprintf(['EBBlayer column covariance smoothing: %d negative patch weights ' ...
         'converted to magnitudes; %d empty patches use self-weight.\n'], ...
        n_negative, nnz(empty_rows));
end

function Qsmooth = ebblayer_smooth_columns(Q, K, nVc, nlayers)
% Average corresponding entries of the local laminar covariance matrices.
% The same nonnegative row-normalized kernel is used for the entire block.

% In layer-major coordinates, each layer-pair block of Q is diagonal.
% Its diagonal is the spatial map of that covariance entry. Smooth the
% map and restore it to the same diagonal, using symmetry for the other
% triangle. No covariance between neighboring columns is introduced.
Ns = size(Q,1);
Qsmooth = spalloc(Ns,Ns,nVc*nlayers*nlayers);
for a = 1:nlayers
    ia = (a-1)*nVc + (1:nVc);
    for b = a:nlayers
        ib = (b-1)*nVc + (1:nVc);
        values = full(diag(Q(ia,ib)));
        block = spdiags(K*values,0,nVc,nVc);
        Qsmooth(ia,ib) = block;
        if a ~= b
            Qsmooth(ib,ia) = block;
        end
    end
end
end

function [Yr, did] = ebb_regress_cols_masked(Y, X, M, minpts)
% Per column, regress y on x over the masked entries only (intercept included):
%   y_reg = y - b*(x - mean_mask(x)),  b from the masked entries.
% did(k) is true if column k had >= minpts masked entries and non-zero x spread.
M   = double(M);
n   = sum(M, 1);
xm  = sum(M .* X, 1) ./ max(n, 1);
ym  = sum(M .* Y, 1) ./ max(n, 1);
xc  = (X - xm) .* M;
yc  = (Y - ym) .* M;
sxx = sum(xc.^2, 1);
b   = sum(xc .* yc, 1) ./ max(sxx, realmin);
did = (n >= minpts) & (sxx > 0);
Yr  = Y;
Yr(:, did) = Y(:, did) - b(did) .* (X(:, did) - xm(did));   % only the masked entries are used afterwards
end