# Security policy

## Supported versions

Only the latest release on [PyPI](https://pypi.org/project/qiime2-its/) receives fixes.

## Reporting a vulnerability

Please do not open a public issue. Report it privately through GitHub: on the repository's
[Security tab](https://github.com/duceppemo/QIIME2_ITS/security), choose "Report a vulnerability".
If you would rather use email, write to <marc-olivier.duceppe@inspection.gc.ca>. Say what the problem
is, how to reproduce it, and which version you used.

This project is maintained by one person: reports are answered as soon as possible. A confirmed
problem is fixed in a new release, and the release notes credit you unless you prefer otherwise.

## Scope

`qiime2-its` runs on your own machine, on files you give it, and starts the tools of your QIIME2
environment (`qiime`, `biom`, `bbduk.sh`). The classifier trainers download from NCBI, or from a URL
you provide. Problems worth reporting include a crafted input file (fastq, metadata, archive) that
makes it write outside the output folder or run a command of the file's choosing.

Vulnerabilities in QIIME2, its plugins or the other tools belong with those projects.
