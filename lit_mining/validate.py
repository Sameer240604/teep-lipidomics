"""
Validation for the literature pipeline.

  A. Rigorous k-fold cross-validation of the relevance classifier (robust
     performance estimate instead of a single split).
  B. A human-review worksheet for the classifier: the cases most worth
     checking (model/label disagreements + uncertain predictions).
  C. A human-review worksheet for the extractions: a random sample of findings
     with the source sentence, so a domain expert can spot-check accuracy.

Outputs two CSVs a reviewer can fill in:
    validation_classifier.csv
    validation_extractions.csv
"""
import os
import csv
import sqlite3
import numpy as np
from sklearn.model_selection import cross_validate, cross_val_predict, StratifiedKFold
import train_classifier as tc

HERE = os.path.dirname(os.path.abspath(__file__))
CORPUS = os.path.join(HERE, "corpus.db")
KNOW = os.path.join(HERE, "knowledge.db")


def load():
    """texts, labels, pmids, titles — aligned."""
    kc = sqlite3.connect(KNOW)
    labels = {p: (1 if n > 0 else 0)
              for p, n in kc.execute("SELECT pmid, n_lipids FROM paper_context")}
    kc.close()
    cc = sqlite3.connect(CORPUS)
    rows = cc.execute("SELECT pmid, title, abstract FROM papers WHERE abstract!=''").fetchall()
    cc.close()
    texts, y, pmids, titles = [], [], [], []
    for pmid, title, abstract in rows:
        if pmid in labels:
            texts.append(f"{title}. {abstract}")
            y.append(labels[pmid]); pmids.append(pmid); titles.append(title)
    return texts, y, pmids, titles


def A_cross_validate(texts, y, cv):
    print("A. Relevance classifier — 5-fold cross-validation (mean +/- std):")
    res = cross_validate(tc.build_pipeline(), texts, y, cv=cv,
                         scoring=["accuracy", "precision", "recall", "f1", "roc_auc"])
    for m in ["accuracy", "precision", "recall", "f1", "roc_auc"]:
        s = res["test_" + m]
        print(f"     {m:9}: {s.mean():.3f} +/- {s.std():.3f}")


def B_classifier_worksheet(texts, y, pmids, titles, cv, n=60):
    # honest out-of-fold probabilities
    prob = cross_val_predict(tc.build_pipeline(), texts, y, cv=cv,
                             method="predict_proba")[:, 1]
    pred = (prob >= 0.5).astype(int)
    cand = []
    for i in range(len(y)):
        disagree = int(pred[i] != y[i])
        uncertain = 0.40 < prob[i] < 0.60
        if disagree or uncertain:
            cand.append((pmids[i], titles[i][:90], y[i],
                         round(float(prob[i]), 3), int(pred[i]), disagree))
    cand.sort(key=lambda r: -r[5])          # disagreements first
    cand = cand[:n]
    path = os.path.join(HERE, "validation_classifier.csv")
    with open(path, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["pmid", "title", "rule_label", "model_prob", "model_pred",
                    "disagreement", "reviewer_correct_label(0/1)"])
        for r in cand:
            w.writerow(list(r) + [""])
    print(f"B. Classifier review worksheet: {len(cand)} cases -> validation_classifier.csv")


def C_extraction_worksheet(n=60):
    k = sqlite3.connect(KNOW)
    total = k.execute("SELECT COUNT(*) FROM findings").fetchone()[0]
    with_snip = k.execute("SELECT COUNT(*) FROM findings WHERE evidence_snippet!=''").fetchone()[0]
    rows = k.execute(
        "SELECT pmid, lipid_name, lipid_class, direction, evidence_snippet, doi "
        "FROM findings WHERE evidence_snippet!='' ORDER BY RANDOM() LIMIT ?",
        (n,)).fetchall()
    k.close()
    path = os.path.join(HERE, "validation_extractions.csv")
    with open(path, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["pmid", "lipid_name", "lipid_class", "direction",
                    "evidence_snippet", "doi", "lipid_ok?(y/n)", "direction_ok?(y/n)"])
        for r in rows:
            w.writerow(list(r) + ["", ""])
    print(f"C. Extraction review worksheet: {len(rows)} findings -> validation_extractions.csv")
    print(f"   (sanity: {with_snip}/{total} = {with_snip/total:.0%} of findings carry an evidence snippet)")


def main():
    texts, y, pmids, titles = load()
    cv = StratifiedKFold(5, shuffle=True, random_state=42)
    A_cross_validate(texts, y, cv)
    print()
    B_classifier_worksheet(texts, y, pmids, titles, cv)
    C_extraction_worksheet()


if __name__ == "__main__":
    main()
