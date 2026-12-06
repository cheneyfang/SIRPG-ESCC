# Provenance: Original archive R/L5.R
# Status: Historical / not final revision
# Note: Retained for provenance; not an end-to-end raw-data pipeline. Historical downstream results are superseded by the revised analyses.
local({
 m=cache("tnk")
 compareCD8(filter(m,dataset%in%disc),"F5C")
})
