"""Helper library used by the CLIPs4U Snakefile.

Everything that used to be inline Python in the Snakefile (config merging,
validation, sample discovery, genome URL construction, ...) lives here so it
can be unit tested without running Snakemake.
"""

__version__ = "0.2.0.dev0"
