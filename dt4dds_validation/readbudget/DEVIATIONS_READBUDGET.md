# Changes after freezing (all made before any held-out test read was decoded)

1. Test-pool layout. The protocol specified one test pool of 20 files (40 for H3). Simulating it failed before any
   reads existed: the 10-nt index codebook (minimum Hamming distance 3) cannot hold 30,000 indices. Each held-out setting
   is therefore tested with 4 independently simulated pools (each its own DT4DDS synthesis, PCR and sequencing seed),
   5 files per pool (10 files of 750 strands for H3), giving the same 20 (40) independent files. The index length,
   frozen predictions, grid rule and success criteria are unchanged. Files are the units of replication; pools are
   reported as a second level.
