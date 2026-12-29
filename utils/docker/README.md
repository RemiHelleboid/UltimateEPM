# UltimateEPM Docker image

The image includes the source code, compiled applications, tests and dependencies.
Only Docker is required on the host.

## Build

Download the [Dockerfile](Dockerfile) and run this command from the same directory.

```bash
docker build -t ultimateepm:latest - < Dockerfile
```

From an existing repository checkout, run this command from the repository root instead.

```bash
docker build -t ultimateepm:latest - < utils/docker/Dockerfile
```

Both commands clone `dev-main` from GitHub. Local source changes are excluded.
The build uses `ubuntu:latest`, installs Gmsh with OpenCASCADE and Python support,
compiles UltimateEPM in Release mode and checks the silicon example.

| Build option | Purpose |
| --- | --- |
| `--build-arg JOBS=2` | Reduce parallel compilation from four jobs to two. |
| `--build-arg UEPM_REF=dev-main` | Select a branch or tag containing `utils/gmsh_install.sh`. |
| `--no-cache --pull` | Refresh the GitHub checkout and base image. |

## Run

```bash
docker run --rm -it ultimateepm:latest
```

The shell starts in `/opt/UltimateEPM/build`. Applications are in `./apps/`.

```bash
./apps/EmpiricalPseudoPotentialMain -m Si -p LGX -b 8 -N 100 -n 10 -j 4 -r si
ctest --output-on-failure
```

## Save results on the host

Files created inside the container are removed on exit with `--rm`.
To keep the silicon results, run the following from the host.

```bash
mkdir -p results
docker run --rm --user "$(id -u):$(id -g)" -v "$PWD/results:/results" \
    ultimateepm:latest ./apps/EmpiricalPseudoPotentialMain \
    -m Si -p LGX -b 8 -N 100 -n 10 -j 4 -r /results/si
```
