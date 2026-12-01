# Third-party data in this folder

The files under `LOC_Os01g01050/` and `LOC_Os01g01130/` (`mini.gfa`, `mini.gff3`) are small pieces (about 36 KB each) cut with
`python -m panannograph subset` from the rice pangenome graph and annotation of the GrAnnoT dataset:

> Marthe, N., Sabot, F. (2025). *Data used for the analysis described in GrAnnoT paper*. DataSuds, V6.
> <https://doi.org/10.23708/DO1RTF>

That dataset is made available under the Creative Commons Attribution 4.0 International licence (CC BY 4.0,
<http://creativecommons.org/licenses/by/4.0/>). The pieces are redistributed here under the same licence, with this attribution. They are cut
from the originals (sequence names, coordinates and annotation text are unchanged); nothing else was altered.

According to the dataset description, the rice annotation comes from the Rice Genome Annotation Project (<https://rice.uga.edu/>), the 12
genomes in the graph from Zhou et al. 2020 (doi:10.1038/s41597-020-0438-2), and the Nipponbare reference from Kawahara et al. 2013
(doi:10.1186/1939-8433-6-4). The terms of those upstream sources were not checked when this notice was written.

The PanAnnoGraph code is licensed under the BSD 3-Clause License (`../../../LICENSE`). This notice covers the data only.
