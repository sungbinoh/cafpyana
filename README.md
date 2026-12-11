# cafpyana

A set of scripts for analyzing SBN CAF files with the python.
Goal is to provide an easy starting point for SBN analysis to everyone.
For more details and instructions, please check [wiki](https://github.com/sungbinoh/cafpyana/wiki).

## **Important for Analyzers!!!**

Gen 2 samples (v10_14_* — recommended): Please use the dev_sbnd_gen2 branch. All new analyses should use this branch, and existing users are strongly encouraged to migrate to Gen 2.

Gen 1 samples (v10_06_* — legacy/deprecated): Use the dev_sbnd_gen1 branch only if your analysis strictly requires Gen 1 samples. This branch is no longer actively developed and is maintained for legacy support only.

The `main` branch aims compatibility to the latest SBND samples.

## Releases
Please check tags for releases!

## Version compatibility
Current `main` branch is based on python v3.9.15.
It is for running the repository without any issue at gpvm servers with the `spack`.
There is no need to open an SL7 image.
If python version is updated in gpvm servers, compatibility issue should be revisited.
