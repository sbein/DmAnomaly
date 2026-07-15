# lxplus Migration Notes

Target lxplus working area:

```bash
/afs/cern.ch/work/s/sbein/HighMetAnalysis/CMSSW_16_1_1/src/DmAnomaly
```

The repository should be cloned directly into `src/DmAnomaly`, not into `src/DmAnomaly/DmAnomaly`.

## Create the GitHub Repository

The NAF currently has no authenticated GitHub CLI and SSH authentication to GitHub is not configured. Create the empty repository from a machine with GitHub credentials:

```bash
gh repo create sbein/DmAnomaly --private --source=. --remote=origin
```

or create `https://github.com/sbein/DmAnomaly` in the browser, then from the NAF repo:

```bash
git remote add origin https://github.com/sbein/DmAnomaly.git
git push -u origin master
git push -u origin naf
```

## Clone on lxplus

```bash
ssh sbein@lxplus.cern.ch
export SCRAM_ARCH=el9_amd64_gcc13
mkdir -p /afs/cern.ch/work/s/sbein/HighMetAnalysis
cd /afs/cern.ch/work/s/sbein/HighMetAnalysis
cmsrel CMSSW_16_1_1
cd CMSSW_16_1_1/src
cmsenv
git clone https://github.com/sbein/DmAnomaly.git DmAnomaly
cd DmAnomaly
```

## CERN Web Publishing Target

The DESY publisher flow can be retained conceptually, but the lxplus branch should write public plots under:

```bash
/eos/user/s/sbein/www/DarkMatterAnomaly
```

This should appear below:

```text
https://sbein.web.cern.ch/
```

The current NAF freeze still contains DESY-specific defaults and command examples. The lxplus branch should either add a CERN-specific publisher config or expose the web output base as a command-line argument everywhere it is needed.

## Large Artifact Transfer From NAF

Run these from the NAF source area when specific products are needed on lxplus. They intentionally keep heavy ROOT outputs outside git.

```bash
cd /data/dust/user/beinsam/DarkMatterAnomaly/CMSSW_15_0_16/src

rsync -av --progress skims/bigchunks/ sbein@lxplus.cern.ch:/afs/cern.ch/work/s/sbein/HighMetAnalysis/CMSSW_16_1_1/src/DmAnomaly/skims/bigchunks/

rsync -av --progress training_samples/ sbein@lxplus.cern.ch:/afs/cern.ch/work/s/sbein/HighMetAnalysis/CMSSW_16_1_1/src/DmAnomaly/training_samples/

rsync -av --progress plots/ sbein@lxplus.cern.ch:/afs/cern.ch/work/s/sbein/HighMetAnalysis/CMSSW_16_1_1/src/DmAnomaly/plots/

rsync -av --progress filelists/ sbein@lxplus.cern.ch:/afs/cern.ch/work/s/sbein/HighMetAnalysis/CMSSW_16_1_1/src/DmAnomaly/filelists/
```

For web-visible plot snapshots:

```bash
rsync -av --progress /afs/desy.de/user/b/beinsam/www/DarkMatterAnomaly/ sbein@lxplus.cern.ch:/eos/user/s/sbein/www/DarkMatterAnomaly/
```

