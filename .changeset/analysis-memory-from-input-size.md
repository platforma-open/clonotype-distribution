---
"@platforma-open/milaboratories.spatiotemporal-analysis": patch
"@platforma-open/milaboratories.spatiotemporal-analysis.software": patch
"@platforma-open/milaboratories.spatiotemporal-analysis.workflow": patch
"@platforma-open/milaboratories.spatiotemporal-analysis.kind": patch
---

The abundance export, distribution analysis and main results import now size memory from their inputs. Analysis reserves extra memory for grouping columns with more than 50 groups or an unknown group count. On supported queues, the analysis can retry twice after an out-of-memory failure, doubling memory each time. Grouping analysis now calculates each row total and maximum once to reduce peak memory for large numbers of groups.
