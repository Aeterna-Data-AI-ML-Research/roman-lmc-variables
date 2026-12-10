# Roman Research Nexus team allocation request

**Proposed team** Roman crowded-field photometry and transit validation\
**Requester** Moran Zavdi\
**Account fields** MyST team name or new-team request, administrator email, and backup contact pending.

## Project justification

This project develops and validates native-pixel time-series photometry for public Nancy Grace Roman Space Telescope commissioning and Galactic Bulge data. The work uses program 1018 WFI09/F146 exposures to assess how crowding, detector masks, and aperture selection affect recovery of simulated transit signals. The next step is to replay the verified 120-exposure commissioning benchmark in a team environment, then evaluate the actual coverage and quality of program 1420 as products become available. The team will publish the versioned software and aggregate benchmark results with artifact checksums.

## Pilot sizing and success criteria

The local pilot verified 120 contiguous Level 2 cutouts and analyzed two 1,024-pixel patches. The retained input archive is about 3 GiB. The successful offline analysis took about 17 minutes at 1.5 CPU cores with one numerical thread and less than 2 GiB of container memory. Cloud timing and charges depend on the actual selected image, instance, and storage. Budget 2 vCPUs, 8 GiB RAM and 15 GiB temporary storage for the replay, subject to the available Nexus server configurations. Allow three hours for data access, verification, the analysis and a repeat. Record actual compute, storage, and egress consumption against the team balance.

Use the locally verified manifest to obtain the same 120 visits and preserve the package versions and single-thread limit. The Nexus platform provides its own images. Record the architecture and build or pin a matching scientific environment there, then recheck SHA-256 for inputs and compare per-trial counts and release-gate results against the local baseline. Allow small floating-point differences across platforms and investigate differences in coverage or detection outcomes. The existing local ARM64 image serves as the verified reference environment.

For survey readiness, request at least 100 GiB of usable team work storage or an equivalent cloud-backed staging arrangement. At the pilot's median 600-pixel cutout size, 8,390 visits retain about 28.3 GiB per patch, before a staging copy and temporary transfers. Keep full exposures in the archive and retain only selected cutouts, manifests, and benchmark results. Scale to the independent field after checking measured cadence and disk capacity. ML training stays paused.

## Account submission and verification

Use the Science Platform section of MyST to view team memberships, balances, and storage or submit a new team request. STScI documents an initial allocation usually starting at 500 credits and an approximate two-week review for team requests. The document above is the technical justification for the application. The project administrator and backup contact must be identified by their MyST account details. [Nexus team accounts and allocations](https://roman-docs.stsci.edu/data-handbook/roman-research-nexus/accounts-and-credit-allocations) · [Nexus storage](https://roman-docs.stsci.edu/data-handbook/roman-research-nexus/storage-resources) · [Local benchmark](ROMAN_DENSE_OVERNIGHT.md)
