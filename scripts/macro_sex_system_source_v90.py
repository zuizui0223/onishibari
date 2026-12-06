#!/usr/bin/env python3
"""v90 macro data availability audit: published three-class sex systems.
No inferred or automatic fine-scale sexual-system labels.
"""
from pathlib import Path
import json
import temporal_sex_function_source_v89 as old
OUT=Path("analysis_results_macro_v90");OUT.mkdir(exist_ok=True)
r=old.dryad("10.5061/dryad.s1rn8pk7n")
(OUT/"source_audit.json").write_text(json.dumps(r,indent=2,allow_nan=False)+"\n")
print("SOURCE_MACRO",json.dumps(r,allow_nan=False),flush=True)
