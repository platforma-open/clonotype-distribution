---
"@platforma-open/milaboratories.spatiotemporal-analysis": patch
"@platforma-open/milaboratories.spatiotemporal-analysis.workflow": patch
"@platforma-open/milaboratories.spatiotemporal-analysis.kind": patch
---

The distribution analysis and main results import now size memory from their input files. On supported queues, the analysis can retry twice after an out-of-memory failure, doubling memory each time.
