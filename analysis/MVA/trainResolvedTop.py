"""
XGBoost training for resolved Top -> W(->jj) + b matching.
Signal (1) = gen-matched top candidate (W jets from W + b from top).
Background (0) = unmatched combinatorial.
Trains on TTH MC, category==3 (fully resolved) events.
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

inDir  = "/work/submit/mariadlf/HmumuRun3/ROOTFILES/TEST/TTHcat/"
outDir = "/home/submit/mariadlf/public_html/HMUMU_STUDYtthad/"
os.makedirs(outDir, exist_ok=True)

# --- samples: all MC in TTHcat (gen-matching labels only valid for signal) ---
mcFiles = {}
if os.path.isdir(inDir):
    for fn in sorted(os.listdir(inDir)):
        if fn.startswith("snapshot_mc_") and fn.endswith(".root"):
            mcFiles.setdefault("MC", []).append(fn)
print(f"Found {sum(len(v) for v in mcFiles.values())} MC files in {inDir}")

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

brGenMatch = "resolvedTop_genMatched"

# feature list: W candidate + b-jet + top candidate variables
allFeatures = [
    ("resolvedWjj_chi2",    "_Wchi2"),
    ("resolvedWjj_mass",        "_Wmass"),
    ("resolvedWjj_dR",      "_WdR"),
    ("resolvedTop_mass",    "_topMass"),
    ("resolvedTop_chi2",    "_topChi2"),
    ("resolvedTop_dRWb",    "_dRWb"),
    ("resolvedWjj_dEta",    "WdEta"),
    ("resolvedWjj_dPhi",    "WdPhi"),
    ("nGoodJetsAll",        "nJets"),
    ("resolvedWjj_pt",          "WptPair"),
    ("resolvedWjj_pt0",     "WptJ1"),
    ("resolvedWjj_pt1",     "WptJ2"),
    ("resolvedWjj_btag0",   "WbtagJ1"),
    ("resolvedWjj_btag1",   "WbtagJ2"),
    ("resolvedTop_bPt",     "bPt"),
    ("resolvedTop_bBtag",   "bBtag"),
    ("resolvedTop_dEtaWb",  "dEtaWb"),
    ("resolvedTop_dPhiWb",  "dPhiWb"),
    ("resolvedTop_pt",      "topPt"),
    ("nBMJets",             "nBjets"),
]

derivedFeatures = []

features = [(br, label) for br, label in allFeatures if br in brNames]
featureBranches = [br for br, _ in features]
featureLabels   = [lab for _, lab in features]

trainFeatureBranches = [br for br, lab in features if not lab.startswith("_")]
trainFeatureLabels   = [lab for _, lab in features if not lab.startswith("_")]

print(f"Features ({len(trainFeatureLabels)}+{len(featureLabels)-len(trainFeatureLabels)} helper): {trainFeatureLabels}")
print(f"Gen-match branch: {brGenMatch}")

# --- load data ---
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
# category==3 (fully resolved) with a valid top candidate
df_res = df.Filter("hasResolvedTop")

brMass = "resolvedTop_mass"
colsToRead = featureBranches + [brGenMatch, brMass]
colsToRead = list(dict.fromkeys(colsToRead))
npData = df_res.AsNumpy(columns=colsToRead)

# deltaPhi stored signed — take abs
if "resolvedWjj_dPhi" in npData:
    npData["resolvedWjj_dPhi"] = np.abs(npData["resolvedWjj_dPhi"])
if "resolvedTop_dPhiWb" in npData:
    npData["resolvedTop_dPhiWb"] = np.abs(npData["resolvedTop_dPhiWb"])

X = np.column_stack([npData[b].astype(np.float64) for b in trainFeatureBranches])

for dLabel, dFunc in derivedFeatures:
    arr = dFunc(npData)
    if arr is not None:
        X = np.column_stack([X, arr.astype(np.float64)])
        trainFeatureLabels.append(dLabel)
        print(f"  added derived feature: {dLabel}")

y = np.array([int(v) for v in npData[brGenMatch]], dtype=np.int32)
massArr = npData[brMass].astype(np.float64)

nTotal = len(y)
print(f"\nResolved top events: {nTotal}")
print(f"  matched (signal): {(y==1).sum()}")
print(f"  unmatched (bkg):  {(y==0).sum()}")
print(f"  matched fraction: {(y==1).sum()/nTotal*100:.1f}%")

for i, lab in enumerate(trainFeatureLabels):
    col = X[:, i]
    print(f"  {lab}: mean={col.mean():.4f} std={col.std():.4f} min={col.min():.4f} max={col.max():.4f}")

# --- train/test split ---
X_train, X_test, y_train, y_test, mass_train, mass_test = train_test_split(
    X, y, massArr, test_size=0.3, random_state=42, stratify=y
)

print(f"\nTraining: {len(X_train)}  Testing: {len(X_test)}")

# --- correlation matrix ---
import pandas as pd
df_corr = pd.DataFrame(X, columns=trainFeatureLabels)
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
    ax.set_xticklabels(allCorrLabels, rotation=45, ha="right", fontsize=8)
    ax.set_yticklabels(allCorrLabels, fontsize=8)
    for i in range(len(allCorrLabels)):
        for j in range(len(allCorrLabels)):
            ax.text(j, i, f"{corr.iloc[i, j]:.2f}", ha="center", va="center", fontsize=6,
                    color="white" if abs(corr.iloc[i, j]) > 0.6 else "black")
    ax.set_title(title)
    nTrain = len(trainFeatureLabels)
    ax.axhline(nTrain - 0.5, color="black", lw=1.5, ls="--")
    ax.axvline(nTrain - 0.5, color="black", lw=1.5, ls="--")
fig.suptitle("Feature correlation (dashed line = auxiliary vars, not in training)", fontsize=13)
fig.tight_layout(rect=[0, 0, 0.92, 0.95])
fig.colorbar(im, ax=axes.ravel().tolist(), shrink=0.6, label="Pearson correlation", pad=0.02)
fig.savefig(outDir + "resolvedTop_xgb_correlation.png", dpi=150, bbox_inches="tight")
fig.savefig(outDir + "resolvedTop_xgb_correlation.pdf", bbox_inches="tight")
print("  saved resolvedTop_xgb_correlation")

# --- XGBoost training ---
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

# --- save model ---
modelPath = outDir + "resolvedTop_xgb_model.json"
model.save_model(modelPath)
print(f"\nModel saved to {modelPath}")

scriptDir = os.path.dirname(os.path.abspath(__file__))
tmvaPath = os.path.join(scriptDir, "output", "resolvedTop_matching_model.root")
tmvaModelName = "bdt_resolvedTop"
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

# --- plot 1: ROC ---
fpr, tpr, _ = roc_curve(y_test, y_pred_test)
fig, ax = plt.subplots(figsize=(7, 6))
ax.plot(fpr, tpr, lw=2, label=f"XGBoost (AUC = {auc_test:.3f})")
ax.plot([0, 1], [0, 1], "k--", lw=1, label="random")
ax.set_xlabel("False positive rate (bkg eff.)")
ax.set_ylabel("True positive rate (sig eff.)")
ax.set_title("Resolved Top matching: ROC curve")
ax.legend(loc="lower right")
ax.grid(alpha=0.3)
fig.savefig(outDir + "resolvedTop_xgb_roc.png", dpi=150, bbox_inches="tight")
fig.savefig(outDir + "resolvedTop_xgb_roc.pdf", bbox_inches="tight")
print("  saved resolvedTop_xgb_roc")

# --- plot 2: importance ---
fig, ax = plt.subplots(figsize=(7, 5))
importance = bdt.get_booster().get_score(importance_type="gain")
fmap = {f"f{i}": lab for i, lab in enumerate(trainFeatureLabels)}
importance_named = {fmap.get(k, k): v for k, v in importance.items()}
labels_sorted = sorted(importance_named, key=importance_named.get, reverse=True)
vals = [importance_named[l] for l in labels_sorted]
ax.barh(range(len(labels_sorted)), vals, align="center")
ax.set_yticks(range(len(labels_sorted)))
ax.set_yticklabels(labels_sorted)
ax.invert_yaxis()
ax.set_xlabel("Importance (gain)")
ax.set_title("Resolved Top XGBoost: feature importance")
fig.savefig(outDir + "resolvedTop_xgb_importance.png", dpi=150, bbox_inches="tight")
fig.savefig(outDir + "resolvedTop_xgb_importance.pdf", bbox_inches="tight")
print("  saved resolvedTop_xgb_importance")

# --- plot 3: BDT score ---
fig, ax = plt.subplots(figsize=(7, 6))
sig_mask = y_test == 1
bkg_mask = y_test == 0
ax.hist(y_pred_test[sig_mask], bins=50, range=(0, 1), density=True,
        histtype="step", lw=2, color="blue", label="matched (signal)")
ax.hist(y_pred_test[bkg_mask], bins=50, range=(0, 1), density=True,
        histtype="step", lw=2, color="red", label="unmatched (bkg)")
ax.set_xlabel("XGBoost score")
ax.set_ylabel("a.u.")
ax.set_title("Resolved Top matching: BDT score")
ax.legend()
ax.grid(alpha=0.3)
fig.savefig(outDir + "resolvedTop_xgb_score.png", dpi=150, bbox_inches="tight")
fig.savefig(outDir + "resolvedTop_xgb_score.pdf", bbox_inches="tight")
print("  saved resolvedTop_xgb_score")

# --- plot 4: overtraining ---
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
fig.savefig(outDir + "resolvedTop_xgb_overtrain.png", dpi=150, bbox_inches="tight")
fig.savefig(outDir + "resolvedTop_xgb_overtrain.pdf", bbox_inches="tight")
print("  saved resolvedTop_xgb_overtrain")

# --- plot 5: top mass in BDT score slices ---
fig, ax = plt.subplots(figsize=(7, 6))
score_bins = [(0.0, 0.3, "BDT < 0.3", "red"),
              (0.3, 0.6, "0.3 < BDT < 0.6", "orange"),
              (0.6, 0.8, "0.6 < BDT < 0.8", "green"),
              (0.8, 1.0, "BDT > 0.8", "blue")]
for lo, hi, lab, col in score_bins:
    sel = (y_pred_test >= lo) & (y_pred_test < hi)
    if sel.sum() > 0:
        ax.hist(mass_test[sel], bins=60, range=(80, 300), density=True,
                histtype="step", lw=2, color=col, label=f"{lab} (N={sel.sum()})")
ax.set_xlabel(r"$m_{Wjjb}$ [GeV]")
ax.set_ylabel("a.u.")
ax.set_title("Resolved Top mass in BDT score slices")
ax.legend(fontsize=9)
ax.grid(alpha=0.3)
fig.savefig(outDir + "resolvedTop_xgb_mass_vs_score.png", dpi=150, bbox_inches="tight")
fig.savefig(outDir + "resolvedTop_xgb_mass_vs_score.pdf", bbox_inches="tight")
print("  saved resolvedTop_xgb_mass_vs_score")

# --- plot 6: 2D score vs top mass ---
fig, axes = plt.subplots(1, 2, figsize=(14, 6))
for ax, mask_sel, title in [(axes[0], sig_mask, "Matched"), (axes[1], bkg_mask, "Unmatched")]:
    h = ax.hist2d(mass_test[mask_sel], y_pred_test[mask_sel],
                  bins=[40, 40], range=[[80, 300], [0, 1]], cmin=1)
    fig.colorbar(h[3], ax=ax, label="events")
    ax.set_xlabel(r"$m_{Wjjb}$ [GeV]")
    ax.set_ylabel("XGBoost score")
    ax.set_title(title)
fig.suptitle("BDT score vs top mass correlation", fontsize=14)
fig.tight_layout()
fig.savefig(outDir + "resolvedTop_xgb_score_vs_mass_2d.png", dpi=150, bbox_inches="tight")
fig.savefig(outDir + "resolvedTop_xgb_score_vs_mass_2d.pdf", bbox_inches="tight")
print("  saved resolvedTop_xgb_score_vs_mass_2d")

# --- plot 7: mean BDT score vs top mass ---
fig, ax = plt.subplots(figsize=(7, 6))
mass_edges = np.linspace(80, 300, 31)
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
                fmt="o-", color=col, ms=4, lw=1.5, label=lab)
ax.set_xlabel(r"$m_{Wjjb}$ [GeV]")
ax.set_ylabel("Mean XGBoost score")
ax.set_title("Mean BDT score vs top mass")
ax.legend()
ax.grid(alpha=0.3)
fig.savefig(outDir + "resolvedTop_xgb_score_profile.png", dpi=150, bbox_inches="tight")
fig.savefig(outDir + "resolvedTop_xgb_score_profile.pdf", bbox_inches="tight")
print("  saved resolvedTop_xgb_score_profile")

print(f"\nAll plots in {outDir}")
