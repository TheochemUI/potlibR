# Security Policy

## Reporting a vulnerability

Email the maintainer at [rgoswami@ieee.org](mailto:rgoswami@ieee.org) with a
description, a way to reproduce the problem, the affected version or commit, and
the expected impact. Do not open a public issue for security matters.

## Supported versions

Security fixes land on `main` and ship in the next `vX.Y.Z` tag. Upgrade to the
latest tag before reporting.

## Scope

In scope: the R functions and the C++ code of this package, also when they read
untrusted `con` files, and its `configure` script.

Out of scope: defects of rgpot, linkcell, readcon-core or R themselves, which
belong to those projects.
