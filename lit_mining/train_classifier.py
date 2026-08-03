"""
Step 4: train a relevance classifier that screens new papers automatically.

Task: given a paper's title + abstract, predict whether it contains usable
lipid findings (relevant) or not. Once trained, new papers can be screened
without re-running the full extraction, keeping the database current.

Labels (silver standard): a paper is 'relevant' (1) if the extraction found at
least one lipid in it, else 'not relevant' (0). These labels come from the
rule-based extractor and can later be upgraded to human/AI labels with no
change to this training code.

Model: TF-IDF (title+abstract) + logistic regression. Saved to
relevance_classifier.joblib for reuse on future papers (see predict()).
"""
import os
import sqlite3
import joblib
from sklearn.feature_extraction.text import TfidfVectorizer
from sklearn.linear_model import LogisticRegression
from sklearn.pipeline import Pipeline
from sklearn.model_selection import train_test_split
from sklearn.metrics import classification_report, confusion_matrix, roc_auc_score

HERE = os.path.dirname(os.path.abspath(__file__))
CORPUS = os.path.join(HERE, "corpus.db")
KNOW = os.path.join(HERE, "knowledge.db")
MODEL_PATH = os.path.join(HERE, "relevance_classifier.joblib")


def load_dataset():
    # labels: n_lipids per paper from the extraction
    kc = sqlite3.connect(KNOW)
    labels = {pmid: (1 if n > 0 else 0)
              for pmid, n in kc.execute(
                  "SELECT pmid, n_lipids FROM paper_context").fetchall()}
    kc.close()

    cc = sqlite3.connect(CORPUS)
    rows = cc.execute(
        "SELECT pmid, title, abstract FROM papers WHERE abstract != ''").fetchall()
    cc.close()

    texts, y = [], []
    for pmid, title, abstract in rows:
        if pmid in labels:
            texts.append(f"{title}. {abstract}")
            y.append(labels[pmid])
    return texts, y


def build_pipeline():
    return Pipeline([
        ("tfidf", TfidfVectorizer(stop_words="english", ngram_range=(1, 2),
                                  min_df=5, max_features=40000, sublinear_tf=True)),
        ("clf", LogisticRegression(max_iter=1000, class_weight="balanced", C=4.0)),
    ])


def top_terms(pipe, n=15):
    vocab = pipe.named_steps["tfidf"].get_feature_names_out()
    coef = pipe.named_steps["clf"].coef_[0]
    order = coef.argsort()
    pos = [(vocab[i], coef[i]) for i in order[::-1][:n]]
    neg = [(vocab[i], coef[i]) for i in order[:n]]
    return pos, neg


def main():
    print("Loading dataset from corpus.db + knowledge.db ...")
    texts, y = load_dataset()
    n, pos = len(y), sum(y)
    print(f"  {n} papers  |  relevant: {pos} ({pos/n:.0%})  |  not: {n-pos}")

    X_tr, X_te, y_tr, y_te = train_test_split(
        texts, y, test_size=0.2, stratify=y, random_state=42)
    print(f"  train: {len(X_tr)}   test: {len(X_te)}")

    print("\nTraining TF-IDF + logistic regression ...")
    pipe = build_pipeline()
    pipe.fit(X_tr, y_tr)

    y_pred = pipe.predict(X_te)
    y_prob = pipe.predict_proba(X_te)[:, 1]
    print("\n=== Held-out test performance ===")
    print(classification_report(y_te, y_pred,
          target_names=["not relevant", "relevant"], digits=3))
    print("Confusion matrix [rows=true, cols=pred]:")
    print(confusion_matrix(y_te, y_pred))
    print(f"ROC-AUC: {roc_auc_score(y_te, y_prob):.3f}")

    pos_terms, neg_terms = top_terms(pipe)
    print("\nTop terms predicting RELEVANT:",
          ", ".join(t for t, _ in pos_terms))
    print("Top terms predicting NOT relevant:",
          ", ".join(t for t, _ in neg_terms))

    # Retrain on all data before saving (use every labelled example)
    pipe.fit(texts, y)
    joblib.dump(pipe, MODEL_PATH)
    print(f"\nModel saved -> {MODEL_PATH}")


def predict(title, abstract):
    """Score a new paper 0-1 for 'contains lipid findings'. For screening."""
    pipe = joblib.load(MODEL_PATH)
    return float(pipe.predict_proba([f"{title}. {abstract}"])[0, 1])


if __name__ == "__main__":
    main()
