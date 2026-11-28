# Cylinder-wake data

The optional wake study uses a real, double-precision vorticity matrix named `VORTALL`. Each of its 151 columns is a 449 × 199 spatial field flattened in MATLAB column-major order. Use the course provider’s authorized copy to reproduce the recorded values. Place `VORTALL.mat` in this directory, or point MATLAB to the file you already have.

```matlab
[file,folder] = uigetfile('*.mat','Select your cylinder-wake MAT-file');
if ~isequal(file,0)
    setenv('VORTALL_FILE',fullfile(folder,file))
    whos('-file',getenv('VORTALL_FILE'),'VORTALL')
end
```

The study checks the variable name and dimensions. The SHA-256 of the reference **file** is `6b7959d456a56d4937921651113131876fd713f944e00da6677ab20d4839ef55`. Saving the same array into a new file can change this checksum.

For related cylinder-flow material, visit the authors’ companion site, select the MATLAB **DATA.zip** download, and inspect the available fields for `VORTALL`. If using another provider-authorized file, check its dimensions, ordering, and clean spectrum before comparing the noisy results. The reproduction record uses the course file. Redistribution permission for that copy has not been established. MAT-files are excluded from the repository. [Brunton and Kutz companion data](https://databookuw.com/)

The other studies generate or define their inputs locally.
