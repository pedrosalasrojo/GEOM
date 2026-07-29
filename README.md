# FUNCTIONS GEOM

This repository contains all R functions used to estimate **Inequality of Opportunity** in the Global Estimates of Opportunity and Mobility (**[GEOM](https://geom.ecineq.org/)**) database. 

The paper describing the database can be found here: [https://researchonline.lse.ac.uk/id/eprint/130992/](https://researchonline.lse.ac.uk/id/eprint/130992/)

## Nature Portfolio submission — replication package

**[`GEOM_replication_package/`](./GEOM_replication_package)** is the folder that supports the Nature
submission for the paper above. It contains everything a reviewer needs — source code, a small
simulated demo dataset, and a README written to Nature's "Code and Software Submission Checklist"
(system requirements, installation guide, demo instructions/expected output/run time, instructions
for use). **If you are reviewing this repository as part of the manuscript's code/software check,
start there — not in the folders below.**

## Other folders in this repository

The `Exante_IOp/` and `Expost_IOp/` folders below are **old versions, not adjusted to the
replication package format** (e.g. the Shapley-decomposition scripts are still mixed into
`Expost_IOp/` instead of split out, and reference PDFs are bundled alongside the code). They are
kept here for continuity/history but are not the folder to use for the Nature submission — use
`GEOM_replication_package/` instead. Both contain mock data, R functions, and supporting references
to estimate ex-ante and ex-post Inequality of Opportunity. The R functions also include resources for plotting trees, ECDF, and other similar plots deployed in GEOM. All functions are documented in PDF files, and scripts providing examples of how to estimate IOp and obtain all results are also included.

### Authors
- [Paolo Brunori](http://www.unicaldine.it/)
- [Pedro Salas-Rojo](https://www.pedrosalasrojo.com/)
- [Pedro Torres-López](https://www.lse.ac.uk/social-policy/people/research-students/pedro-torres-lopez)

### Contact
For further clarifications, please reach out to [pedro.salas@cunef.edu](mailto:pedro.salas@cunef.edu).

These R functions are intended to help with research tasks. The responsibility for using them correctly lies with the user. 
