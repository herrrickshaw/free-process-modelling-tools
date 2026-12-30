"""Compare the column results with the printed Aspen Plus values. Prints a Markdown table."""
import csv, os
R = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results"); TOOLS = (("openmodelica", "OpenModelica + OMChemSim"), ("biosteam", "BioSTEAM"), ("thermo", "`thermo` + solver in this repo"))
def load(t): return {int(r["phenol_lbmol_h"]): r for r in csv.DictReader(open(os.path.join(R, f"column_{t}.csv")))}
def md():
    d = [(n, load(t)) for t, n in TOOLS]; out = ["| Phenol, lbmol/h | Aspen Plus | " + " | ".join(n for n, _ in d) + " |", "|" + "---|" * (len(d) + 2)]
    for q in sorted(d[0][1]):
        a = float(d[0][1][q]["aspen_mch"]); c = [f"{float(x[q]['mch'])*100:.2f}% ({(float(x[q]['mch'])-a)*100:+.2f})" if x.get(q, {}).get("converged") == "True" else "not solved" for _, x in d]; out.append(f"| {q} | {a*100:.2f}% | " + " | ".join(c) + " |")
    return "\n".join(out)
if __name__ == "__main__": print(md())
