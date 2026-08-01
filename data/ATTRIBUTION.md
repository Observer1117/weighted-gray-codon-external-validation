# Data attribution

The score and metadata files are frozen MaveDB API records retrieved on 27 July
2026. Exact paths, byte counts, SHA-256 digests, transcript sources, and
retrieval time are recorded in `frozen_input_manifest.json`. Raw response bytes
were not edited. The processed cohorts, predictions, tables, and figures are
transformations made by this project; the transformation code and methods are
included in the bundle.

## MaveDB score sets

| Score set | Creators/publication | MaveDB URN | Source license | Changes |
| --- | --- | --- | --- | --- |
| BAP1 SGE | Waters et al.; `10.1038/s41588-024-01799-3` | `urn:mavedb:00000662-0-1` | [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) | Raw bytes unchanged; derived filtering, normalization, and modeling documented in the code. |
| DDX3X SGE scores for clinical use | Radford et al.; `10.1038/s41467-023-43041-4` | `urn:mavedb:00000658-0-1` | [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) | Raw bytes unchanged; derived filtering, normalization, and modeling documented in the code. |
| BRCA1 SGE Normalized Scores | Findlay et al.; `10.1038/s41586-018-0461-z` | `urn:mavedb:00000097-0-2` | [CC0 1.0](https://creativecommons.org/publicdomain/zero/1.0/) | Raw bytes unchanged; derived filtering, normalization, and modeling documented in the code. |
| RAD51C SGE | Olvera-León et al.; `10.1016/j.cell.2024.08.039` | `urn:mavedb:00000673-0-1` | [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) | Raw bytes unchanged; derived filtering, normalization, and modeling documented in the code. |
| Complete VHL SGE data | Buckley et al.; `10.1038/s41588-024-01800-z` | `urn:mavedb:00000675-a-1` | [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) | Raw bytes unchanged; derived filtering, normalization, and modeling documented in the code. |
| BRCA2 exons 15-26 in humanized mouse embryonic stem cells | Sahu et al.; `10.1038/s41586-024-08349-1` | `urn:mavedb:00001242-a-1` | [CC0 1.0](https://creativecommons.org/publicdomain/zero/1.0/) | Raw bytes unchanged; derived filtering, normalization, and modeling documented in the code. |
| BRCA2 exons 15-26 in HAP1 cells | Huang et al.; `10.1038/s41586-024-08388-8` | `urn:mavedb:00001279-a-1` | [CC0 1.0](https://creativecommons.org/publicdomain/zero/1.0/) | Raw bytes unchanged; derived filtering, normalization, and modeling documented in the code. |

Each source record is available at
`https://www.mavedb.org/score-sets/<percent-encoded-URN>`. The exact license
object returned by MaveDB is preserved in each `data/raw/*.metadata.json` file.
No additional data-use policy was asserted in the frozen records.

## Reference sequences and matrices

- Ensembl CDS sequences were retrieved through Ensembl REST using the exact
  stable transcript identifiers in `dataset_registry.json`. Ensembl states that
  data produced by the project are freely available for use. The source URLs
  and SHA-256 digests are frozen in `frozen_input_manifest.json`.
- RefSeq CDS sequences, the standard genetic-code table, BLOSUM62, and PAM250
  were retrieved from NCBI. NCBI is acknowledged as the source; this project
  does not purport to relicense third-party material that may be incorporated
  into an NCBI resource.

Reuse of raw inputs must follow the source-specific terms above. Reuse of the
project's code, manuscript, and author-created analytical outputs follows the
scope map in the repository root `LICENSE` file.
