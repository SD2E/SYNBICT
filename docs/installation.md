# Installation

## Create the conda environment (recommended)

The repo ships with [`environment.yml`](../environment.yml), which provisions Python and the external tools SYNBICT shells out to (`minimap2`, `bwa`, `blast`, `emboss`, `yosys`) along with required Python packages. This covers the `-bwa`, `-minimap2`, `-blastn` and `-flashtext` modes and the logic-gate scripts.

Clone the repo, then create and activate the env from the SYNBICT root:

```bash
git clone https://github.com/SD2E/SYNBICT.git
cd SYNBICT

conda env create -f environment.yml
conda activate synbict_conda
```

After activating the env, install SYNBICT itself in editable mode:

```bash
pip install -e .
```

Check that it runs:

```bash
python -m sequences_to_features --help
```

To update the env later after editing `environment.yml`:

```bash
conda env update -f environment.yml --prune
```

To verify your active env matches the spec file:

```bash
conda compare environment.yml
```

Prokka is optional and not included in `environment.yml` (only some of its dependencies are). If you need protein-level annotation (`-prokka` mode), follow the steps in the next section.

## Install Prokka (optional, for `-prokka` mode)

Prokka enables protein-level annotation. Skip this section if you don't need `-prokka`. The steps below assume the `synbict_conda` env is active and you are in the SYNBICT root directory.

SYNBICT was tested with Prokka **1.14.6**. It runs the `prokka` found on `PATH`; if there is none, it falls back to `./prokka-1.14.6/bin/prokka` relative to the directory you run it from ([sequences_to_features/ProkkaAligner.py:8](../sequences_to_features/ProkkaAligner.py#L8)). Use the release tarball, not `git clone`, so that the directory is named `prokka-1.14.6/` and the fallback also works.

**1. Download and extract the Prokka 1.14.6 release tarball**

```bash
wget https://github.com/tseemann/prokka/archive/refs/tags/v1.14.6.tar.gz
tar -xzf v1.14.6.tar.gz   # creates ./prokka-1.14.6/
```

**2. Add Prokka to PATH**

```bash
export PROKKA_HOME="$PWD/prokka-1.14.6"
export PATH="$PATH:$PROKKA_HOME/bin"

echo "export PROKKA_HOME=\"$PWD/prokka-1.14.6\"" >> ~/.bashrc
echo 'export PATH="$PATH:$PROKKA_HOME/bin"' >> ~/.bashrc
source ~/.bashrc
```

**3. Install Prokka's runtime dependencies into `synbict_conda`**

```bash
conda install -c conda-forge -c bioconda \
    openjdk \
    perl-bioperl \
    perl-datetime \
    perl-xml-simple \
    perl-digest-md5 \
    "gsl=2.5.*"
```

The versions confirmed working in `synbict_conda` are `gsl=2.5`, `perl-bioperl=1.6.924`, and `perl-xml-simple=2.22`.

**4. Build the Prokka BLAST database**

```bash
prokka --setupdb
```

Check that it runs:

```bash
prokka --version
```

Prokka now works with `-prokka` mode in `sequences_to_features.py`. See the [Protein Annotation (Prokka)](annotation.md#protein-annotation-prokka) section for usage.

## Manual installation (alternative)

To install without conda, run the command below after changing directories to SYNBICT. It installs SYNBICT and its Python dependencies (pySBOL2, Biopython, FlashText, lxml, pysam) from PyPI. The external tools are not installed this way: put `bwa`, `minimap2`, `blastn` (BLAST+), and `yosys` on your `PATH` yourself for the modes that need them.

```bash
pip install .
```
