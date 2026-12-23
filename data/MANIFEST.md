# Source-data manifest

All files are unmodified copies of the publisher or archive versions, bundled so the audit can be reproduced offline.
`scripts/reproduce.py` checks them against `data/SHA256SUMS`.

| File | Description | Bytes | SHA-256 | Official URL | DOI |
|---|---|---:|---|---|---|
| `PMC9145680.xml` | Giliberti et al. 2022, JATS full-text XML | 88157 | `91e2c6719d81e913a19ef9f82b62a5f17edf93c3b6905566097519165ca2b0b8` | https://www.ebi.ac.uk/europepmc/webservices/rest/PMC9145680/fullTextXML (also https://pmc.ncbi.nlm.nih.gov/articles/PMC9145680/) | 10.3390/nu14102116 |
| `giliberti2022.pdf` | Giliberti et al. 2022, publisher PDF (9 pages) | 513411 | `77ae3565ed7e99c84332085b5065e01dbb802ccfd736c2ce467a85270f6ecf65` | https://www.mdpi.com/2072-6643/14/10/2116/pdf (redirects to https://mdpi-res.com/d_attachment/nutrients/nutrients-14-02116/article_deploy/nutrients-14-02116.pdf) | 10.3390/nu14102116 |
| `di_lullo_2021_NRD-6-184.pdf` | Di Lullo et al. 2021 sibling paper, publisher PDF | 458084 | `06aaaec271286aee4d2ae7c04a4055b5fd7acea0053b5148ef174362bd8f0405` | https://www.oatext.com/pdf/NRD-6-184.pdf | 10.15761/NRD.1000184 |

Notes:
- Identifiers for Giliberti et al. 2022: PMCID PMC9145680, PMID 35631257.
- Re-downloaded on 21 Dec 2026: the MDPI PDF and the OAT PDF are byte-identical to the bundled copies. The Europe PMC XML is byte-different from the bundled PMC XML (different serialisation), but its tables and body text are identical.
- Licence: Giliberti et al. 2022 is open access under CC BY 4.0, © 2022 the authors.
