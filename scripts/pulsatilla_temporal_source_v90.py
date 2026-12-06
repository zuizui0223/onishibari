#!/usr/bin/env python3
"""v90: correct public data record, not software record. Hash-pin the archived files.
No raw plant or location identifiers exported. Macro source audit is separate.
"""
from pathlib import Path
import io,json,hashlib,urllib.parse,re
import pandas as pd
import numpy as np
import temporal_sex_function_source_v89 as old
from sex_transition_empirical_v70 import get
OUT=Path("analysis_results_temporal_v90");OUT.mkdir(exist_ok=True)
RECORD=10121671
FILES={"Pistil_availability.csv":"351a7194afc7614e4655ef6fc6ae6cec",
"Pistil_availability_detail.csv":"a0b0fcd818575e52e321910e6c698e39",
"Pistil_availability_onlyB.csv":"5274b1965db52d7e89ea1ba2ad79cd28",
"population.csv":"5c7fe7ad18b70c9942885e9c0bed2c76",
"README.md":"286c510fb3af4773cc56df865d72e85c",
"Resolution_SexualConflict.csv":"289516678ce5c936ef465919551bc575",
"SA_Index.csv":"6057231b5b1e3de5112b758a2fa5f496"}
def main():
    report={"record":RECORD,"doi":"10.5061/dryad.rbnzs7hj0","files":[],"errors":[]}
    for name,pin in FILES.items():
        try:
            b=get("https://zenodo.org/records/"+str(RECORD)+"/files/"+urllib.parse.quote(name)+"?download=1")
            if hashlib.md5(b).hexdigest()!=pin:raise ValueError("archive md5 mismatch")
            rec=old.inspect(name,b)
            rec["archive_md5"]=pin
            if name=="README.md":
                # Published variable definitions; cap text; no data rows.
                t=b.decode("utf-8-sig",errors="replace")
                rec["variable_documentation"]=t[:8000]
            if name.endswith(".csv"):
                d=pd.read_csv(io.BytesIO(b))
                rec["numeric_columns"]={str(c):{"nonmissing":int(d[c].notna().sum()),"min":float(d[c].min()),"max":float(d[c].max())} for c in d.select_dtypes(include="number").columns if re.search(r"date|day|doy|duration|pistil|stamen|fitness|availab|flower|onset",str(c),re.I) and d[c].notna().any()}
            report["files"].append(rec)
        except Exception as e:report["errors"].append(name+": "+type(e).__name__)
    report["status"]="data_schema_acquired" if any("tables" in x for x in report["files"]) else "not_acquired"
    (OUT/"pulsatilla_audit.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    print("SOURCE_PULSATILLA",json.dumps(report,allow_nan=False),flush=True)
if __name__=="__main__":main()
