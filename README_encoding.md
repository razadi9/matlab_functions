# Visual feature encoding (MATLAB)

Add this directory to the MATLAB path. All new routines accept observations x
features and observations x targets, independent of dataset/brain region.

## Read features from HDF5

```matlab
layers = {'relu1','relu3','fc6'}; % stored order, not alphabetical
[F,row] = funFeatureFileInfo('features.h5',imageIDs,layers);
v = funH5ReadFields('features.h5',{'/relu3'});
X = single(v{1}(:,row)'); % observations x features, caller order
```

`funFeatureFileInfo(f,imageIDs,layers,options)` reads the image catalog,
dimensions, completion flag, optional provenance and full SHA-256, without
loading feature matrices. Empty IDs return the full catalog; repeated IDs
are allowed in the requested observations, but not in the stored catalog.
Specify all layer names in the original storage order. Options: `fid`
(caller-owned file handle), `normalizeID` (function on strings),
`expectedVersion`, `expectedGrid`, `expectedInputSize`,
`expectedDimensions`, `expectedWeightsSHA256` (uint8 digest),
`requireProvenance` (default false; require all four optional metadata
datasets), `verifyStable` (false; hash before and after validation).
Returns metadata F, one-based row indices, and optionally canonical names.
It performs no writes. Hashing large files is I/O intensive.

## PCA and ridge fit

```matlab
mu = mean(Xtrain,1);
[V,s,nPC] = funRandomizedPCA(Xtrain-mu,128,struct('seed',1));
Ztest = (Xtest-mu)*V;
[Yhat,Model] = funPCARidgeFit(Xtrain,Ytrain,Xtest, ...
    struct('maxPC',128,'lambda',0.1));
```

`funRandomizedPCA(A,k,options)` accepts an already-centered single/double
training matrix. Returns truncated loading matrix V, computed singular values
s, and retained numerical rank nPC. Options: seed=1, oversample=24,
powerIterations=1. Uses local mt19937ar RNG and the TVSD numerical tolerance.

`funPCARidgeFit(Xtrain,Ytrain,Xtest,options)` returns raw predictions, optional
Model (group means, V, keep mask, score scales and beta), and optional Info
(centered predictions, trainActive, nPC, test group response baseline).
Options: maxPC=256, lambda=.1 (positive; scaled covariance objective),
seed=1, oversample=24, powerIterations=1, precision='single' (or 'double'),
standardize=true, usePCA=true, returnModel=true. Use no PCA only for modest
feature counts. To remove recording-group offsets supply groupTrain and
groupTest; otherwise use global training means. Every test group must occur
in training. All inputs must be finite real values. No test targets enter the
fit. Use Model.V and centered features, divide by Model.scale, then multiply
by Model.beta and add the matching Model.muY row to reproduce raw predictions.
When PCA is disabled use the feature columns indicated by Model.keep instead.

## Nested cross-validated encoding

```matlab
R = funEncodingCV({X1,X2,X3},Y,foldID, ...
    struct('maxPC',256,'lambda',0.1,'groups',sessionID));
% or stream feature matrices: @(i) returns observations x features
R = funEncodingCV(@(i) loadRepresentation(i),Y,foldID, ...
    struct('nRepresentations',3,'groups',sessionID));
```

X may be one matrix, a cell of matrices, or a loader function. Y rows must
match X and foldID. Supply independent folds (e.g. grouped by recording block
or repeated-image ID). The function does not generate/modify folds. Options:
all fit settings above plus groups (default one global group), nestedCV
(default true), nRepresentations (required for a loader), progress (optional
callback accepting representation index and count). Supports 1–255
representations; non-nested CV is restricted to a single representation.
At least 3 folds are required for nested CV; every inner/outer training set
must contain the groups used for its held-out observations.

Outputs: prediction, predictionCentered, responseCentered (N x targets);
rCentered, rRaw, R2 (per target), foldR/foldRRaw/foldR2 (fold x target),
selectedLayerID, trainActive, nPC (fold x target), foldLabels (sorted original
fold labels); layerR/layerRRaw/layerR2 (representation x target),
layerFoldR/layerFoldRRaw/layerFoldR2/layerInnerSSE/layerInnerR2
(fold x target x representation), layerOuterNPC and layerInnerNPC.
R2 is relative to zero on centered held-out responses, i.e. the training
group-mean baseline, not a test-set mean. R2VsDayMean is a legacy alias.
The shared fit minimizes inner SSE per target; ties select the first
representation. Lambda and maxPC are fixed inputs, not tuned on outer data.
PCA and all normalization are fitted only on training rows. Local seeds:
base+100*l per representation, +i*K+j for an inner pair (i<j), +k for an outer
fit, matching TVSD v2. Reuse a fit that excludes the same two folds. Model
parameters are not retained across folds. No production data writes.

Existing TVSD regression launcher:
```bash
sbatch scripts/run_test_a2_encoding.sh
```
(run from the TVSD project root).
