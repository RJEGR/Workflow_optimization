# Stage 1 integration test

The CI job `ci-stage1-curation` runs the full Stage 1 pipeline on
`tests/data/mini_conoserver.xml` (6 entries crafted so that each of the four
filters is exercised at least once). Expected outcome:

| entry  | reason it should be dropped/kept   |
|--------|------------------------------------|
| NTEST01 | DROP — name@feature="patent"       |
| NTEST02 | KEEP                               |
| NTEST03 | DROP — contains 'N' base           |
| NTEST04 | DROP — nucleotide length < 100     |
| NTEST05 | DROP — protein does not start with 'M' |
| NTEST06 | KEEP                               |

The CI asserts:
  * `ids_identical=TRUE`
  * `mmseqs_safe=TRUE`
  * `no_pipe_concat=TRUE`
  * `n_records_nuc == n_records_prot`
  * `n_records_nuc > 0`
