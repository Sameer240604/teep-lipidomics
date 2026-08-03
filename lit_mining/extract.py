"""
Stages 2 & 4 (automated): send each fetched abstract to Claude and get back
a structured screening decision + lipid findings. This is the production
version of what was done by hand in build_sample_db.py.

Usage:
    export ANTHROPIC_API_KEY=sk-...      # your key
    python extract.py                    # reads papers.json -> findings.json

Requires:  pip install anthropic
Cost note: one short request per paper; abstracts only (cheap).
"""
import json
import os
from anthropic import Anthropic

MODEL = "claude-sonnet-5"          # fast + capable for structured extraction

# The structured shape we want back, expressed as a tool schema so the model
# must return valid JSON in exactly this form.
EXTRACTION_TOOL = {
    "name": "record_lipid_findings",
    "description": "Record whether a lipidomics paper is useful and, if so, "
                   "the specific lipid findings it reports.",
    "input_schema": {
        "type": "object",
        "properties": {
            "relevant": {
                "type": "boolean",
                "description": "True only if the abstract reports specific "
                               "lipids or lipid classes changing in a "
                               "biological context.",
            },
            "reason": {"type": "string",
                       "description": "One line: why relevant or not."},
            "disease_or_condition": {"type": "string"},
            "sample_type": {"type": "string",
                            "description": "plasma, serum, neuron, brain, "
                                           "liver, cell line, etc."},
            "cell_line": {"type": "string"},
            "instrument": {"type": "string",
                           "description": "e.g. LC-MS/MS, Orbitrap, MALDI-MSI"},
            "findings": {
                "type": "array",
                "items": {
                    "type": "object",
                    "properties": {
                        "lipid_name": {"type": "string"},
                        "lipid_class": {"type": "string"},
                        "direction": {"type": "string",
                                      "enum": ["increased", "decreased",
                                               "unchanged", "altered"]},
                        "pathway": {"type": "string"},
                        "evidence_quote": {"type": "string",
                                           "description": "Short quote from "
                                           "the abstract supporting this."},
                        "confidence": {"type": "number"},
                    },
                    "required": ["lipid_name", "direction", "evidence_quote"],
                },
            },
        },
        "required": ["relevant", "reason", "findings"],
    },
}

PROMPT = (
    "You are screening lipidomics literature. Read the abstract and extract "
    "only what it actually states. Do not invent lipids, directions, or "
    "pathways. If no specific lipid change is reported, set relevant=false "
    "and return an empty findings list. Normalise lipid names to LIPID MAPS "
    "shorthand where possible (e.g. 'phosphatidylcholine' -> 'PC').\n\n"
    "Title: {title}\n\nAbstract: {abstract}"
)


def extract_one(client, paper):
    msg = client.messages.create(
        model=MODEL,
        max_tokens=1500,
        tools=[EXTRACTION_TOOL],
        tool_choice={"type": "tool", "name": "record_lipid_findings"},
        messages=[{"role": "user",
                   "content": PROMPT.format(title=paper["title"],
                                            abstract=paper["abstract"])}],
    )
    for block in msg.content:
        if block.type == "tool_use":
            return block.input
    return None


def main():
    client = Anthropic()  # reads ANTHROPIC_API_KEY from environment
    papers = json.load(open("papers.json"))
    results = []
    for p in papers:
        data = extract_one(client, p)
        if not data:
            continue
        data.update({"pmid": p["pmid"], "doi": p["doi"], "year": p["year"]})
        results.append(data)
        flag = "USEFUL" if data.get("relevant") else "skip  "
        print(f"[{flag}] {p['pmid']}  {len(data.get('findings', []))} findings")
    json.dump(results, open("findings.json", "w"), indent=2)
    print(f"\nWrote findings.json ({len(results)} papers processed)")


if __name__ == "__main__":
    main()
