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

## CI image

[Dockerfile.ci](Dockerfile.ci) provides Ubuntu 26.04, GCC and G++ 15, CMake,
OpenMPI, BLAS, LAPACK and Gmsh 4.15.0 with OpenCASCADE. The image contains
the toolchain only. CI supplies the source checkout at run time.

### 1. Build locally

Run from the repository root. The final `utils` argument makes
`gmsh_install.sh` available to the build.

```bash
docker build --pull -f utils/docker/Dockerfile.ci \
    -t ultimateepm-ci:gcc15-gmsh4.15.0 utils
```

Use `--build-arg JOBS=2` to reduce memory usage during Gmsh compilation.
If you override `GMSH_REF`, update the image tag to match.

### 2. Validate the checkout

```bash
docker run --rm -v "$PWD:/workspace:ro" \
    ultimateepm-ci:gcc15-gmsh4.15.0 \
    bash utils/docker/check-ci.sh /tmp/ultimateepm-build
```

This mounts the current checkout read-only, including local edits. CMake
downloads dependencies and builds in the container. The check requires MPI
and runs CTest with failure output. An empty test suite fails the check.
The container and build directory are discarded on exit.

### 3. Publish to Docker Hub

Use the `ci-` tag prefix to distinguish toolchain images from application
images in [remzerrr/ultimate_epm](https://hub.docker.com/r/remzerrr/ultimate_epm).
Enter a Docker Hub access token with write permission at the password prompt.
If Docker requires `sudo`, use it consistently for login, tag, push and logout.

```bash
image=docker.io/remzerrr/ultimate_epm:ci-gcc15-gmsh4.15.0
docker login -u remzerrr
docker tag ultimateepm-ci:gcc15-gmsh4.15.0 "$image"
docker push "$image"
docker logout
```

Record the SHA-256 digest printed by the push for the GitHub Actions job
container. If the Docker Hub repository is private, configure pull credentials
in GitHub Actions before switching the workflow to this image.
