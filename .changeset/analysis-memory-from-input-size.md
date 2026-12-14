---
"@platforma-open/milaboratories.spatiotemporal-analysis": patch
"@platforma-open/milaboratories.spatiotemporal-analysis.workflow": patch
"@platforma-open/milaboratories.spatiotemporal-analysis.kind": patch
---

The distribution analysis requests memory from the size of its input table instead of a fixed 8 GiB, and the main results import sizes itself from its file, so large datasets no longer run out of memory and small ones start sooner. A step that runs out of memory now retries up to twice, each time with double the memory.
