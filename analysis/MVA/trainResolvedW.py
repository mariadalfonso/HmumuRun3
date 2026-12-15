"""
XGBoost training for resolved W->jj matching.
Signal (1) = gen-matched dijet pair (both jets from the same W/Z).
Background (0) = unmatched combinatorial.
Trains on WH+ZH+TTH MC, resolved-only events.
"""
import ROOT
import numpy as np
import xgboost as xgb
from sklearn.model_selection import train_test_split
from sklearn.metrics import roc_curve, auc, roc_auc_score
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import os, json

ROOT.gROOT.SetBatch()

num_cores = 64
ROOT.ROOT.EnableImplicitMT(num_cores)
os.environ['OMP_NUM_THREADS'] = str(num_cores)

inDir  = "/work/submit/mariadlf/HmumuRun3/ROOTFILES/TEST/VHcat/"
outDir = "/home/submit/mariadlf/public_html/HMUMU_STUDYVhad/"
os.makedirs(outDir, exist_ok=True)

# --- samples ---
mcFiles = {
    "WH":  ["snapshot_mc_12_2024_VHcat.root", "snapshot_mc_13_2024_VHcat.root"],
    # ZH (mc14) excluded: Z->qq, not a real W
    "TTH": ["snapshot_mc_15_2024_VHcat.root"],
}

# --- detect branch naming ---
def getBranchNames(fname):
    try:
        f = ROOT.TFile.Open(fname)
        if not f or f.IsZombie():
            return []
        t = f.Get("events")
        if not t:
            f.Close()
            return []
        names = [b.GetName() for b in t.GetListOfBranches()]
        f.Close()
        return names
    except:
        return []

brNames = []
for proc in mcFiles:
    for fn in mcFiles[proc]:
        brNames = getBranchNames(inDir + fn)
        if brNames:
            break
    if brNames:
        break
if not brNames:
    raise RuntimeError("No readable files found")

if "hasResolvedW" in brNames:
    pre = "resolvedWjj_"
    cutResolved = "hasResolvedW"
    brGenMatch  = "resolvedW_genMatched"
elif "hasResolvedV" in brNames:
    pre = "resolvedVjj_"
    cutResolved = "hasResolvedV"
    brGenMatch  = "resolvedV_genMatched"
else:
    raise RuntimeError("No resolved W/V branches found")

# feature list: use what's available
allFeatures = [
    (f"{pre}chi2",        "_chi2"),   # auxiliary only (derived from mass)
    ("goodWjj_mass",      "_mass"),   # auxiliary only (cut on mass separately)
    (f"{pre}dR",          "_dR"),     # auxiliary only (= sqrt(dEta^2+dPhi^2))
    (f"{pre}dEta",        "dEta"),
    (f"{pre}dPhi",        "dPhi"),
    ("nGoodJetsAll",      "nJets"),
    ("goodWjj_pt",        "ptPair"),
    (f"{pre}pt0",         "ptJ1"),
    (f"{pre}pt1",         "ptJ2"),
]

derivedFeatures = []

# features starting with _ are loaded but not used directly (only for derived)
_hiddenPrefixes = ["_"]

features = [(br, label) for br, label in allFeatures if br in brNames]
featureBranches = [br for br, _ in features]
featureLabels   = [lab for _, lab in features]

# separate visible (training) vs helper-only features
trainFeatureBranches = [br for br, lab in features if not lab.startswith("_")]
trainFeatureLabels   = [lab for _, lab in features if not lab.startswith("_")]

print(f"Branch prefix: {pre}")
print(f"Features ({len(trainFeatureLabels)}+{len(featureLabels)-len(trainFeatureLabels)} helper): {trainFeatureLabels}")
print(f"Gen-match branch: {brGenMatch}")

# --- load data with RDataFrame (fast + reliable) ---
allFiles = []
for proc, files in mcFiles.items():
    for fn in files:
        path = inDir + fn
        if os.path.exists(path):
            try:
                f = ROOT.TFile.Open(path)
                if f and not f.IsZombie() and f.Get("events"):
                    allFiles.append(path)
                if f:
                    f.Close()
            except:
                print(f"  skipping {fn} (zombie/unreadable)")
                continue

print(f"Loading {len(allFiles)} files...")
df = ROOT.RDataFrame("events", allFiles)
# train on all resolved candidates (no chi2 preselection) so BDT and mass cuts are independent
df_res = df.Filter(f"{pre}chi2 < 999 && !hasFatJetW")

brMass = "goodWjj_mass"
colsToRead = featureBranches + [brGenMatch, brMass]
colsToRead = list(dict.fromkeys(colsToRead))  # deduplicate
npData = df_res.AsNumpy(columns=colsToRead)

# deltaPhi stored signed in snapshots — take abs for training
if f"{pre}dPhi" in npData:
    npData[f"{pre}dPhi"] = np.abs(npData[f"{pre}dPhi"])

X = np.column_stack([npData[b].astype(np.float64) for b in trainFeatureBranches])

# add derived features
for dLabel, dFunc in derivedFeatures:
    arr = dFunc(npData)
    if arr is not None:
        X = np.column_stack([X, arr.astype(np.float64)])
        trainFeatureLabels.append(dLabel)
        print(f"  added derived feature: {dLabel}")

y = np.array([int(v) for v in npData[brGenMatch]], dtype=np.int32)
massArr = npData[brMass].astype(np.float64)

nTotal = len(y)
print(f"\nResolved events: {nTotal}")
print(f"  matched (signal): {(y==1).sum()}")
print(f"  unmatched (bkg):  {(y==0).sum()}")
print(f"  matched fraction: {(y==1).sum()/nTotal*100:.1f}%")

# feature sanity check
for i, lab in enumerate(trainFeatureLabels):
    col = X[:, i]
    print(f"  {lab}: mean={col.mean():.4f} std={col.std():.4f} min={col.min():.4f} max={col.max():.4f}")

# --- train/test split ---
X_train, X_test, y_train, y_test, mass_train, mass_test = train_test_split(
    X, y, massArr, test_size=0.3, random_state=42, stratify=y
)

print(f"\nTraining: {len(X_train)}  Testing: {len(X_test)}")

# --- correlation matrix (training features + auxiliary mass/chi2) ---
import pandas as pd
df_corr = pd.DataFrame(X, columns=trainFeatureLabels)
# add auxiliary variables for correlation checks
auxVars = {}
for br, lab in features:
    if lab.startswith("_"):
        cleanLab = lab.lstrip("_")
        auxVars[cleanLab] = npData[br].astype(np.float64)
        df_corr[cleanLab] = auxVars[cleanLab]
allCorrLabels = trainFeatureLabels + list(auxVars.keys())

fig, axes = plt.subplots(1, 3, figsize=(21, 7))
for ax, sel, title in [(axes[0], np.ones(len(y), dtype=bool), "All"),
                        (axes[1], y == 1, "Matched"),
                        (axes[2], y == 0, "Unmatched")]:
    corr = df_corr.loc[sel, allCorrLabels].corr()
    im = ax.imshow(corr, vmin=-1, vmax=1, cmap="RdBu_r", aspect="auto")
    ax.set_xticks(range(len(allCorrLabels)))
    ax.set_yticks(range(len(allCorrLabels)))
    ax.set_xticklabels(allCorrLabels, rotation=45, ha="right", fontsize=9)
    ax.set_yticklabels(allCorrLabels, fontsize=9)
    for i in range(len(allCorrLabels)):
        for j in range(len(allCorrLabels)):
            ax.text(j, i, f"{corr.iloc[i, j]:.2f}", ha="center", va="center", fontsize=7,
                    color="white" if abs(corr.iloc[i, j]) > 0.6 else "black")
    ax.set_title(title)
    # draw separator line before auxiliary vars
    nTrain = len(trainFeatureLabels)
    ax.axhline(nTrain - 0.5, color="black", lw=1.5, ls="--")
    ax.axvline(nTrain - 0.5, color="black", lw=1.5, ls="--")
fig.suptitle("Feature correlation (dashed line = auxiliary vars, not in training)", fontsize=13)
fig.tight_layout(rect=[0, 0, 0.92, 0.95])
fig.colorbar(im, ax=axes.ravel().tolist(), shrink=0.6, label="Pearson correlation",
             pad=0.02)
fig.savefig(outDir + "resolvedW_xgb_correlation.png", dpi=150, bbox_inches="tight")
fig.savefig(outDir + "resolvedW_xgb_correlation.pdf", bbox_inches="tight")
print("  saved resolvedW_xgb_correlation")

# --- XGBoost training (unweighted, sklearn API for TMVA compatibility) ---
bdt = xgb.XGBClassifier(
    objective="binary:logistic",
    eval_metric="auc",
    tree_method="hist",
    n_jobs=num_cores,
    max_depth=4,
    learning_rate=0.1,
    n_estimators=200,
    subsample=0.8,
    colsample_bytree=0.8,
    min_child_weight=100,
    random_state=42,
    early_stopping_rounds=20,
)

print("\nTraining XGBoost...")
bdt.fit(X_train, y_train,
        eval_set=[(X_train, y_train), (X_test, y_test)],
        verbose=20)

model = bdt.get_booster()

# --- save model (JSON for standalone use) ---
modelPath = outDir + "resolvedW_xgb_model.json"
model.save_model(modelPath)
print(f"\nModel saved to {modelPath}")

# --- save model (TMVA format for Hmm.py, same as classification_xgb.py) ---
tmvaPath = "output/resolvedW_matching_model.root"
tmvaModelName = "bdt_resolvedW"
# all training variable names (direct branches + derived) for TMVA
tmvaVarNames = [br for br, lab in features if not lab.startswith("_")]
tmvaVarNames += [lab for lab, _ in derivedFeatures]
ROOT.TMVA.Experimental.SaveXGBoost(bdt, tmvaModelName, tmvaPath, num_inputs=len(tmvaVarNames))
variables_ = ROOT.TList()
for var in tmvaVarNames:
    variables_.Add(ROOT.TObjString(var))
fOut = ROOT.TFile(tmvaPath, "UPDATE")
fOut.WriteObject(variables_, "variables")
fOut.Close()
print(f"TMVA model saved to {tmvaPath} as {tmvaModelName}")
print(f"  variables: {tmvaVarNames}")

# --- evaluation ---
y_pred_test  = bdt.predict_proba(X_test)[:, 1]
y_pred_train = bdt.predict_proba(X_train)[:, 1]

auc_test  = roc_auc_score(y_test, y_pred_test)
auc_train = roc_auc_score(y_train, y_pred_train)
print(f"\nAUC train: {auc_train:.4f}  test: {auc_test:.4f}")

# --- plot 1: ROC curve ---
fpr, tpr, _ = roc_curve(y_test, y_pred_test)

fig, ax = plt.subplots(figsize=(7, 6))
ax.plot(fpr, tpr, lw=2, label=f"XGBoost (AUC = {auc_test:.3f})")
ax.plot([0, 1], [0, 1], "k--", lw=1, label="random")
ax.set_xlabel("False positive rate (bkg eff.)")
ax.set_ylabel("True positive rate (sig eff.)")
ax.set_title("Resolved W matching: ROC curve")
ax.legend(loc="lower right")
ax.grid(alpha=0.3)
fig.savefig(outDir + "resolvedW_xgb_roc.png", dpi=150, bbox_inches="tight")
fig.savefig(outDir + "resolvedW_xgb_roc.pdf", bbox_inches="tight")
print("  saved resolvedW_xgb_roc")

# --- plot 2: feature importance ---
fig, ax = plt.subplots(figsize=(7, 5))
importance = bdt.get_booster().get_score(importance_type="gain")
# map f0,f1,... back to readable labels
fmap = {f"f{i}": lab for i, lab in enumerate(trainFeatureLabels)}
importance_named = {fmap.get(k, k): v for k, v in importance.items()}
labels_sorted = sorted(importance_named, key=importance_named.get, reverse=True)
vals = [importance_named[l] for l in labels_sorted]
ax.barh(range(len(labels_sorted)), vals, align="center")
ax.set_yticks(range(len(labels_sorted)))
ax.set_yticklabels(labels_sorted)
ax.invert_yaxis()
ax.set_xlabel("Importance (gain)")
ax.set_title("Resolved W XGBoost: feature importance")
fig.savefig(outDir + "resolvedW_xgb_importance.png", dpi=150, bbox_inches="tight")
fig.savefig(outDir + "resolvedW_xgb_importance.pdf", bbox_inches="tight")
print("  saved resolvedW_xgb_importance")

# --- plot 3: BDT score distribution (matched vs unmatched) ---
fig, ax = plt.subplots(figsize=(7, 6))
sig_mask = y_test == 1
bkg_mask = y_test == 0
ax.hist(y_pred_test[sig_mask], bins=50, range=(0, 1), density=True,
        histtype="step", lw=2, color="blue", label="matched (signal)")
ax.hist(y_pred_test[bkg_mask], bins=50, range=(0, 1), density=True,
        histtype="step", lw=2, color="red", label="unmatched (bkg)")
ax.set_xlabel("XGBoost score")
ax.set_ylabel("a.u.")
ax.set_title("Resolved W matching: BDT score")
ax.legend()
ax.grid(alpha=0.3)
fig.savefig(outDir + "resolvedW_xgb_score.png", dpi=150, bbox_inches="tight")
fig.savefig(outDir + "resolvedW_xgb_score.pdf", bbox_inches="tight")
print("  saved resolvedW_xgb_score")

# --- plot 4: overtraining check ---
fig, ax = plt.subplots(figsize=(7, 6))
sig_train = y_train == 1
bkg_train = y_train == 0
ax.hist(y_pred_train[sig_train], bins=50, range=(0, 1), density=True,
        histtype="stepfilled", alpha=0.3, color="blue", label="train matched")
ax.hist(y_pred_train[bkg_train], bins=50, range=(0, 1), density=True,
        histtype="stepfilled", alpha=0.3, color="red", label="train unmatched")
ax.hist(y_pred_test[sig_mask], bins=50, range=(0, 1), density=True,
        histtype="step", lw=2, color="blue", label="test matched")
ax.hist(y_pred_test[bkg_mask], bins=50, range=(0, 1), density=True,
        histtype="step", lw=2, color="red", label="test unmatched")
ax.set_xlabel("XGBoost score")
ax.set_ylabel("a.u.")
ax.set_title("Overtraining check")
ax.legend(fontsize=9)
ax.grid(alpha=0.3)
fig.savefig(outDir + "resolvedW_xgb_overtrain.png", dpi=150, bbox_inches="tight")
fig.savefig(outDir + "resolvedW_xgb_overtrain.pdf", bbox_inches="tight")
print("  saved resolvedW_xgb_overtrain")

# --- plot 5: mass distribution in BDT score slices ---
fig, ax = plt.subplots(figsize=(7, 6))
score_bins = [(0.0, 0.3, "BDT < 0.3", "red"),
              (0.3, 0.6, "0.3 < BDT < 0.6", "orange"),
              (0.6, 0.8, "0.6 < BDT < 0.8", "green"),
              (0.8, 1.0, "BDT > 0.8", "blue")]
for lo, hi, lab, col in score_bins:
    sel = (y_pred_test >= lo) & (y_pred_test < hi)
    if sel.sum() > 0:
        ax.hist(mass_test[sel], bins=60, range=(40, 160), density=True,
                histtype="step", lw=2, color=col, label=f"{lab} (N={sel.sum()})")
ax.set_xlabel(r"$m_{jj}$ [GeV]")
ax.set_ylabel("a.u.")
ax.set_title("Resolved W mass in BDT score slices")
ax.legend(fontsize=9)
ax.grid(alpha=0.3)
fig.savefig(outDir + "resolvedW_xgb_mass_vs_score.png", dpi=150, bbox_inches="tight")
fig.savefig(outDir + "resolvedW_xgb_mass_vs_score.pdf", bbox_inches="tight")
print("  saved resolvedW_xgb_mass_vs_score")

# --- plot 6: 2D correlation BDT score vs mass ---
fig, axes = plt.subplots(1, 2, figsize=(14, 6))
for ax, mask_sel, title in [(axes[0], sig_mask, "Matched"), (axes[1], bkg_mask, "Unmatched")]:
    h = ax.hist2d(mass_test[mask_sel], y_pred_test[mask_sel],
                  bins=[40, 40], range=[[40, 160], [0, 1]], cmin=1)
    fig.colorbar(h[3], ax=ax, label="events")
    ax.set_xlabel(r"$m_{jj}$ [GeV]")
    ax.set_ylabel("XGBoost score")
    ax.set_title(title)
fig.suptitle("BDT score vs mass correlation", fontsize=14)
fig.tight_layout()
fig.savefig(outDir + "resolvedW_xgb_score_vs_mass_2d.png", dpi=150, bbox_inches="tight")
fig.savefig(outDir + "resolvedW_xgb_score_vs_mass_2d.pdf", bbox_inches="tight")
print("  saved resolvedW_xgb_score_vs_mass_2d")

# --- plot 7: mean BDT score vs mass (profile) ---
fig, ax = plt.subplots(figsize=(7, 6))
mass_edges = np.linspace(40, 160, 31)
mass_centers = 0.5 * (mass_edges[:-1] + mass_edges[1:])
for sel, lab, col, ls in [(sig_mask, "matched", "blue", "-"), (bkg_mask, "unmatched", "red", "--")]:
    means, stds = [], []
    for i in range(len(mass_edges) - 1):
        msel = sel & (mass_test >= mass_edges[i]) & (mass_test < mass_edges[i + 1])
        if msel.sum() > 10:
            means.append(y_pred_test[msel].mean())
            stds.append(y_pred_test[msel].std() / np.sqrt(msel.sum()))
        else:
            means.append(np.nan)
            stds.append(0)
    ax.errorbar(mass_centers, np.array(means, dtype=float), yerr=np.array(stds, dtype=float),
                fmt="o-", color=col, ms=4, lw=1.5, label=lab, ls=ls)
ax.set_xlabel(r"$m_{jj}$ [GeV]")
ax.set_ylabel("Mean XGBoost score")
ax.set_title("Mean BDT score vs mass")
ax.legend()
ax.grid(alpha=0.3)
fig.savefig(outDir + "resolvedW_xgb_score_profile.png", dpi=150, bbox_inches="tight")
fig.savefig(outDir + "resolvedW_xgb_score_profile.pdf", bbox_inches="tight")
print("  saved resolvedW_xgb_score_profile")

print(f"\nAll plots in {outDir}")
