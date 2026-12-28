# Choosing an FFT mesh for a fixed cell
\page mbx_fft_mesh Choosing an FFT mesh for a fixed cell

MBX chooses a mesh from the grid density by default. For a fixed cell on a single rank, `pme_mesh.py` writes a new MBX settings file with matching electrostatic and dispersion dimensions. Use the full cell-vector lengths in angstroms, including framework replication.

```sh
python3 src/raspakit/mbx/gpu-pme/pme_mesh.py /path/to/mbx.json /path/to/mbx-smooth.json --cell 51.7456 51.7456 34.35 --pad-smooth
```

Select the new file with `Systems[].MBXSettingsFile`. `--pad-smooth` rounds each original dimension up to a product of 2, 3, 5 and 7. Where possible it uses ordinary density settings for odd dimensions, because MBX checks explicitly supplied dimensions for evenness. When the three axes cannot share a density it uses even fixed dimensions. `--explicit NA NB NC` requests a particular shape, including downsampling. `--alpha` changes both Ewald splitting parameters in inverse angstroms. Without this argument both splitting parameters retain their input values.

Changing the PME mesh or Ewald splitting parameter changes the numerical energy at finite real-space cutoff and interpolation order. Check the actual chosen mesh, energy components and induced dipoles for the target system before using the new settings. The helper writes a separate file and refuses to overwrite an existing one. For changing cells, regenerate settings for the new cell or use the native density settings.
