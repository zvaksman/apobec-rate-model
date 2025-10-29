#!/usr/bin/env python3

"""
APOBEC Rate-Based Excess Model
Computes A3A vs A3B contributions using background rates and WT affinities.

Input:
  --test_file   text file containing:
       sample_id
       Total_mutations
       Total_TC
       Total_YTC
       Total_RTC
  (case-insensitive, value must be 2nd whitespace-separated column)

Outputs:
  {sample_id}_APOBEC_RateBased_Model_and_Results.docx
  {sample_id}_APOBEC_report.txt
  {sample_id}_training_table.tsv
  {sample_id}_test_samples.tsv
  {sample_id}_apobec_rate_results.json
"""

import argparse, sys, json
from docx import Document
from docx.oxml import OxmlElement
import pandas as pd
import numpy as np


# --------------------------- CLI ---------------------------
def parse_args():
    p = argparse.ArgumentParser()
    p.add_argument("--test_file", required=True, help="Input text file with required values.")
    return p.parse_args()


# ---------------------- Helper: Word math formatting ----------------------
def add_math(doc, text):
    p = doc.add_paragraph()
    oMathPara = OxmlElement('m:oMathPara')
    oMath = OxmlElement('m:oMath')
    r = OxmlElement('m:r')
    t = OxmlElement('m:t')
    t.text = text
    r.append(t)
    oMath.append(r)
    oMathPara.append(oMath)
    p._p.append(oMathPara)


# ---------------------- Parse Test File ----------------------
def parse_test_file(path):
    required = {
        "sample_id": None,
        "total_mutations": None,
        "total_tc": None,
        "total_ytc": None,
        "total_rtc": None
    }

    with open(path) as f:
        for line in f:
            parts = line.strip().split()
            if len(parts) < 2:
                continue
            key = parts[0].lower()
            val = parts[1]
            if key in required:
                if key == "sample_id":
                    required[key] = val
                else:
                    required[key] = float(val)

    missing = [k for k,v in required.items() if v is None]
    if missing:
        raise ValueError(f"Missing entries in test file: {', '.join(missing)}")

    return {
        "sample_id": required["sample_id"],
        "M": required["total_mutations"],
        "TC": required["total_tc"],
        "Y": required["total_ytc"],
        "R": required["total_rtc"]
    }


# ---------------------- Training Panel ----------------------
TRAIN = {
    "metric": [
        "Total mutations, all contexts","Total TC","Total YTC","Total RTC",
        "Percent YTC","Percent RTC","Total YTCW","Total RTCW",
        "Percentage of YTCW versus NTCW","Percentage of YTCW versus NTCNN"
    ],
    "A3AM1":[1363,96,57,39,59.4,40.6,42,24,63.6,43.8],
    "A3AM2":[2204,139,86,53,61.9,38.1,60,35,63.2,43.2],
    "A3AWT1":[3164,658,458,200,69.6,30.4,372,164,69.4,56.5],
    "A3AWT2":[2337,405,282,123,69.6,30.4,221,105,67.8,54.6],
    "A3AWT3":[5256,2426,1797,629,74.1,25.9,1539,542,74.0,63.4],
    "A3AWT4":[2057,625,463,162,74.1,25.9,399,138,74.3,63.8],
    "A3AWT5":[5057,2377,1750,627,73.6,26.4,1492,538,73.5,62.8],
    "A3AWT6":[3093,681,477,204,70.0,30.0,391,169,69.8,57.4],
    "A3BM1":[2078,123,76,47,61.8,38.2,41,33,55.4,33.3],
    "A3BM2":[1646,97,60,37,61.9,38.1,34,26,56.7,35.1],
    "A3BWT1":[2346,485,250,235,51.5,48.5,181,184,49.6,37.3],
    "A3BWT2":[2247,444,217,227,48.9,51.1,157,184,46.0,35.4],
    "A3BWT3":[2504,476,224,252,47.1,52.9,166,189,46.8,34.9],
    "A3BWT4":[1920,337,164,173,48.7,51.3,121,139,46.5,35.9],
    "A3BWT5":[2652,291,139,152,47.8,52.2,96,111,46.4,33.0],
    "A3H1":[1772,173,122,51,70.5,29.5,86,34,71.7,49.7],
    "A3H2":[1732,173,121,52,69.9,30.1,90,31,74.4,52.0],
    "GFP1":[1230,89,52,37,58.4,41.6,31,22,58.5,34.8],
    "GFP2":[1850,136,91,45,66.9,33.1,57,32,64.0,41.9]
}
df = pd.DataFrame(TRAIN).set_index("metric").T


# ---------------------- Backgrounds & Affinities ----------------------
def group_rate(sample_list, sig="Total YTC"):
    return df.loc[sample_list, sig].sum() / df.loc[sample_list,"Total mutations, all contexts"].sum()

bgA = [s for s in df.index if s.startswith(("A3AM","A3BM","GFP"))]
bgB = [s for s in df.index if s.startswith("A3H")]
A3AWT = [s for s in df.index if s.startswith("A3AWT")]
A3BWT = [s for s in df.index if s.startswith("A3BWT")]

bgA_Y, bgA_R = group_rate(bgA,"Total YTC"), group_rate(bgA,"Total RTC")
bgB_Y, bgB_R = group_rate(bgB,"Total YTC"), group_rate(bgB,"Total RTC")

def affinities(WT, bgY, bgR):
    sumY=sumR=0
    for s in WT:
        tot=df.loc[s,"Total mutations, all contexts"]
        ry=df.loc[s,"Total YTC"]/tot
        rr=df.loc[s,"Total RTC"]/tot
        sumY+=tot*max(0,ry-bgY)
        sumR+=tot*max(0,rr-bgR)
    total=sumY+sumR
    return dict(sumY=sumY, sumR=sumR, fY=sumY/total if total>0 else 0, fR=sumR/total if total>0 else 0)

aff = {
    "bgA":{"A3A":affinities(A3AWT,bgA_Y,bgA_R),"A3B":affinities(A3BWT,bgA_Y,bgA_R),"Y":bgA_Y,"R":bgA_R},
    "bgB":{"A3A":affinities(A3AWT,bgB_Y,bgB_R),"A3B":affinities(A3BWT,bgB_Y,bgB_R),"Y":bgB_Y,"R":bgB_R}
}


# ---------------------- Solve mixtures ----------------------
def solve_mix(Y_ex,R_ex,fYA,fRA,fYB,fRB,aA,aB):
    F=np.array([[aA*fYA,aB*fYB],[aA*fRA,aB*fRB]])
    return np.linalg.solve(F,[Y_ex,R_ex])


# ---------------------- Main ----------------------
args=parse_args()
test=parse_test_file(args.test_file)

M,testY,testR=test["M"],test["Y"],test["R"]
results={}

for bg in ("bgA","bgB"):
    bgY, bgR = aff[bg]["Y"], aff[bg]["R"]
    obsY, obsR = testY/M, testR/M
    Y_ex,M_ex = M*(obsY-bgY), M*(obsR-bgR)
    A3A,A3B=aff[bg]["A3A"],aff[bg]["A3B"]

    raw=solve_mix(Y_ex,M_ex,A3A["fY"],A3A["fR"],A3B["fY"],A3B["fR"],1,1)
    adj=solve_mix(Y_ex,M_ex,A3A["fY"],A3A["fR"],A3B["fY"],A3B["fR"],2,1.5)

    results[bg]=dict(
        Y_excess=float(Y_ex), R_excess=float(M_ex),
        raw=dict(A3A=float(raw[0]),A3B=float(raw[1])),
        adj=dict(A3A=float(adj[0]),A3B=float(adj[1]))
    )

# ---------------------- Output Files ----------------------
sid=test["sample_id"]

# Save JSON
with open(f"{sid}_apobec_rate_results.json","w") as f: json.dump(results,f,indent=2)

# Training TSV
df.T.to_csv(f"{sid}_training_table.tsv",sep="\t")

# Test TSV
with open(f"{sid}_test_samples.tsv","w") as f:
    f.write("sample_id\tTotal_mutations\tTotal_TC\tTotal_YTC\tTotal_RTC\n")
    f.write(f"{sid}\t{M}\t{test['TC']}\t{testY}\t{testR}\n")

# Text summary
with open(f"{sid}_APOBEC_report.txt","w") as f:
    f.write(f"Sample {sid}\n")
    for bg in results:
        r=results[bg]
        f.write(f"\n{bg}: Y_ex={r['Y_excess']:.2f}, R_ex={r['R_excess']:.2f}\n")
        f.write(f"Raw A3A={r['raw']['A3A']:.2f}, A3B={r['raw']['A3B']:.2f}\n")
        f.write(f"Adj  A3A={r['adj']['A3A']:.2f}, A3B={r['adj']['A3B']:.2f}\n")

# Word doc
doc=Document()
doc.add_heading(f"APOBEC Model Results for {sid}",level=1)
doc.add_paragraph(f"Total Mutations = {M}, YTC = {testY}, RTC = {testR}")
doc.add_heading("Backgrounds & Affinities",level=2)
for bg in aff:
    doc.add_paragraph(f"{bg}: Y_rate={aff[bg]['Y']:.6f}, R_rate={aff[bg]['R']:.6f}")
doc.add_heading("Model Results",level=2)
for bg in results:
    r=results[bg]
    doc.add_paragraph(f"{bg}: Raw A3A={r['raw']['A3A']:.2f}, Raw A3B={r['raw']['A3B']:.2f}")
    doc.add_paragraph(f"     Adj A3A={r['adj']['A3A']:.2f}, Adj A3B={r['adj']['A3B']:.2f}")
doc.save(f"{sid}_APOBEC_RateBased_Model_and_Results.docx")

print("Done.")
print("Generated files:")
print(f"{sid}_APOBEC_RateBased_Model_and_Results.docx")
print(f"{sid}_APOBEC_report.txt")
print(f"{sid}_training_table.tsv")
print(f"{sid}_test_samples.tsv")
print(f"{sid}_apobec_rate_results.json")
