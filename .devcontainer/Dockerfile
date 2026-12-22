# Image of the TabFlux development container (.devcontainer/Dockerfile)
#
# What: the TabFlux image plus one ordinary user, for working in VS Code (or
#   Positron) with exactly the software of a container run: R 4.5.3 and its
#   pinned packages, Quarto, and the TabPFN Python environment (PyTorch with
#   its own CUDA libraries).
# When: built by .devcontainer/devcontainer.json when VS Code opens the
#   repository in the container ("Dev Containers: Reopen in Container"), to run
#   the step files in scripts/steps/ by hand. Nothing else uses this file.
# How to use it: docs/getting-started/interactive.md ("Step by step").

# Start FROM the TabFlux image instead of building it again: with the image on
# the machine, the first opening takes a minute or two. Docker pulls the image
# from GitHub's registry (ghcr.io) when it is not there yet. To use an image
# built from this checkout instead, build it under the same name, from the
# repository root, before opening the container:
#   docker build -t ghcr.io/ilivius/tabflux:1.7.0 .
# The tag follows the release: update it with every version bump, here and in
# devcontainer.json ("build" > "args"), whose value overrides this default.
ARG TABFLUX_IMAGE=ghcr.io/ilivius/tabflux:1.7.0
FROM ${TABFLUX_IMAGE}

# Add an ordinary user, tabflux. The TabFlux image has only root, and files
# that root writes into the mounted checkout (run folders, the cFMD download)
# would belong to root on the host and could not be deleted without sudo.
# On a Linux host VS Code changes the UID and GID of tabflux to yours
# (updateRemoteUserUID in devcontainer.json), so what a run writes is yours.
# .cache/tabpfn in its home folder is where devcontainer.json mounts the host's
# TabPFN cache (model weights and the Prior Labs API key). It is made here and
# given to tabflux: left to Docker, the mount would create it, and .cache
# above it, as root.
RUN useradd --create-home --shell /bin/bash tabflux \
 && mkdir -p /home/tabflux/.cache/tabpfn \
 && chown -R tabflux:tabflux /home/tabflux
