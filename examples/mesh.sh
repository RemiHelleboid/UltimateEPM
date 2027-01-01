# Full-zone silicon mesh shared by the DOS and bulk FBMC examples.
"$apps/bz_mesh.epm" --mode conduction --level 0 --mesh "${mesh_size:-0.3}" \
    --bz-domain full --nogui -o bz_geometry.msh
# The band exporter appends fields to existing files. Start with fresh geometry.
if [[ -f bz_bands.msh ]]; then mv bz_bands.msh bz_bands.previous.msh; fi
"$apps/bz_bands.epm" -f bz_geometry.msh -m Si -c 2 -v 4 -n 10 \
    --bz-domain full -j "$threads" -w -o bz_bands.msh
