"""
Run the whole literature-mining pipeline end to end.

    python run_pipeline.py               # full build (fetch is resumable)
    python run_pipeline.py --skip-fetch  # reuse existing corpus.db

Steps:
    1. fetch_corpus      -> corpus.db          (all lipidomics papers, 5 yrs)
    2. extract_free      -> knowledge.db       (structured findings)
    3. build_associations-> lipid_disease_assoc (lipid<->disease table)
    4. train_classifier  -> relevance_classifier.joblib
"""
import argparse
import time

import fetch_corpus
import extract_free
import build_associations
import train_classifier


def banner(msg):
    print("\n" + "=" * 68 + f"\n  {msg}\n" + "=" * 68)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--skip-fetch", action="store_true",
                    help="reuse existing corpus.db instead of fetching")
    ap.add_argument("--skip-train", action="store_true",
                    help="skip training the relevance classifier")
    args = ap.parse_args()

    t0 = time.time()
    if not args.skip_fetch:
        banner("STEP 1/4  Fetch corpus (PubMed)")
        fetch_corpus.main()
    else:
        print("Step 1 skipped (using existing corpus.db).")

    banner("STEP 2/4  Extract findings")
    extract_free.main()

    banner("STEP 3/4  Build lipid-disease associations")
    build_associations.main()

    if not args.skip_train:
        banner("STEP 4/4  Train relevance classifier")
        train_classifier.main()
    else:
        print("Step 4 skipped.")

    banner(f"Pipeline complete in {time.time()-t0:.0f}s")


if __name__ == "__main__":
    main()
