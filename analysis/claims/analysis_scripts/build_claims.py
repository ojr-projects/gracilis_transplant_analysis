"""claims_text.md + claim_numbers.py -> plots_and_tables/CLAIMS.md, plots_and_tables/claims.tsv, outputs_raw/claim_numbers.tsv."""
import os
import re

import pandas as pd

import claim_numbers as cn

STRENGTHS = ["Strong", "Moderate", "Weak", "Negative result", "Descriptive", "Lead"]
FIELDS = ["claim", "evidence", "caveat", "figure", "extra"]


def parse(text):
    """Split into ('text', section, string) and ('claim', section, dict)."""
    parts, section = [], ""
    for para in re.split(r"\n{2,}", text.strip()):
        if para.startswith("## "):
            section = para[3:].strip()
        if para.startswith("=== "):
            head, *lines = para.split("\n")
            slug, strength = [x.strip() for x in head[4:].split("|")]
            assert strength in STRENGTHS, head
            d = dict(slug=slug, strength=strength)
            for ln in lines:
                k, v = ln.split(": ", 1)
                assert k in FIELDS and k not in d, (slug, ln[:60])
                d[k] = v.strip()
            assert "claim" in d and "evidence" in d, slug
            parts.append(("claim", section, d))
        else:
            parts.append(("text", section, para))
    return parts


def main():
    parts = parse(open(os.path.join(cn.HERE, "claims_text.md")).read())
    ids, num, lead = {}, 0, 0
    for kind, _, d in parts:
        if kind == "claim":
            assert d["slug"] not in ids, d["slug"]
            if d["strength"] == "Lead":
                lead += 1
                ids[d["slug"]] = f"L{lead}"
            else:
                num += 1
                ids[d["slug"]] = str(num)
    rows, out, table = [], [], []

    def fill(s, cid):
        def one(m):
            v, shown, src, q = cn.resolve(m.group(1))
            rows.append((cid, m.group(1), q, v, shown, src))
            return shown
        s = re.sub(r"\{([^{}]+)\}", one, s)
        s = re.sub(r"\(\[\[(\w+)\]\](?:, \[\[(\w+)\]\])*\)", lambda m: "(" + refs(re.findall(r"\w+", m.group(0))) + ")", s)
        return re.sub(r"\[\[(\w+)\]\]", lambda m: refs([m.group(1)]), s)

    def refs(slugs):
        n = [ids[x] for x in slugs]
        return ("claim " if len(n) == 1 else "claims ") + (n[0] if len(n) == 1 else ", ".join(n[:-1]) + " and " + n[-1])

    for kind, section, d in parts:
        if kind == "text":
            out.append(fill(d, "text: " + (section or "opening")))
            continue
        cid = ids[d["slug"]]
        got = {k: fill(d[k], cid) for k in ["claim", "evidence", "caveat"] if k in d}
        extra = [x.strip() for x in re.sub(r"\{[^{}]+\}", lambda m: fill(m.group(0), cid), d.get("extra", "")).split(";") if x.strip()]
        src = list(dict.fromkeys(s for r in rows if r[0] == cid for s in r[5].split("; ")))
        src += [x for x in extra if x not in src]
        fig = d.get("figure", "")
        for f in src + ([fig] if fig else []):
            assert os.path.exists(os.path.join(cn.REPO, f)), (cid, f)
        assert src or d["slug"] == "", d["slug"]
        block = [f"**{cid}. {got['claim']}**", "", f"- **Evidence:** {got['evidence']}", f"- **Strength:** {d['strength'].lower() if d['strength'] != 'Lead' else 'lead, not a claim'}"]
        if "caveat" in got:
            block.append(f"- **Caveat:** {got['caveat']}")
        block.append("- **Source:** " + ", ".join(f"`{x}`" for x in src))
        if fig:
            block.append(f"- **Figure:** `{fig}`")
        out.append("\n".join(block))
        table.append((cid, re.sub(r"^\d+\. ", "", section), got["claim"], got["evidence"], d["strength"].lower(), got.get("caveat", ""), "; ".join(src), fig))
    open(os.path.join(cn.TOPIC, "plots_and_tables", "CLAIMS.md"), "w").write("\n\n".join(out) + "\n")
    cols = ["id", "section", "claim", "evidence", "strength", "caveat", "source_table", "figure"]
    T = pd.DataFrame(table, columns=cols)
    T.to_csv(os.path.join(cn.TOPIC, "plots_and_tables", "claims.tsv"), sep="\t", index=False)
    N = pd.DataFrame(rows, columns=["claim_id", "key", "quantity", "value", "shown", "source_file"]).drop_duplicates()
    N.to_csv(os.path.join(cn.TOPIC, "outputs_raw", "claim_numbers.tsv"), sep="\t", index=False)
    print(T.strength.value_counts().to_string(), "\nnumbers:", len(N))


if __name__ == "__main__":
    main()
