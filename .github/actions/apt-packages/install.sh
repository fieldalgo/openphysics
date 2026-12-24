#!/usr/bin/env bash
# Install Ubuntu packages that are missing. Usage: install.sh FOLDER PACKAGE..., with the .deb files kept in
# FOLDER from an earlier run, or empty; the files a download brings are left there for the cache.
#
# Usually a few small files are missing (185 kB for Gmsh's libraries), but `apt-get update` fetched 15 MB of
# package lists for them, and on 2026-12-23 a slow mirror did not finish that in 150 s. So, in order, until the
# packages are there: the kept files, the package lists of the runner image, noble's lists from the runner's
# mirror, the same from Ubuntu's own server. Every step has a time limit. Installed packages are not upgraded.
# APT_PACKAGES_COMPONENTS names the parts of the archive whose lists are fetched, main unless set.
set -uo pipefail

folder=${1:?folder for the .deb files}
shift
packages=("$@")
components=${APT_PACKAGES_COMPONENTS:-main}
mirrors=(${APT_PACKAGES_MIRRORS:-http://azure.archive.ubuntu.com/ubuntu http://archive.ubuntu.com/ubuntu})
limit=${APT_PACKAGES_LIMIT:-75}
mkdir -p "$folder"
folder=$(realpath "$folder")

missing() {
  local package
  for package in "${packages[@]}"; do
    dpkg-query -W -f '${db:Status-Status}\n' "$package" 2> /dev/null | grep -qx installed || echo "$package"
  done
}

# A runner lives for one job, so apt's look for services to restart afterwards is time lost.
apt() {
  sudo env NEEDRESTART_SUSPEND=1 DEBIAN_FRONTEND=noninteractive timeout -k 5 "$limit" apt-get -o Acquire::Retries=2 -o Acquire::http::Timeout=20 \
    -o DPkg::Lock::Timeout=30 "$@"
}

# From files only: with no package source apt downloads nothing, and it checks the dependencies before it
# changes anything.
install_files() {
  compgen -G "$folder/*.deb" > /dev/null || return 1
  apt -o Dir::Etc::sourcelist="$work/none/list" -o Dir::Etc::sourceparts="$work/none" install -y \
    --no-install-recommends "$folder"/*.deb
  # Judged by the packages, not by apt's exit status: on a slow runner the time limit can stop apt after it has
  # installed everything, and there would be nothing left for the next steps to download.
  [ -z "$(missing)" ] && return 0
  # dpkg refuses every later step while a stopped one is unfinished
  sudo timeout -k 5 "$limit" dpkg --configure -a
  [ -z "$(missing)" ]
}

# Download what is missing with the given package lists, then install it.
download() {
  sudo rm -rf "$archives" && mkdir -p "$archives/partial"
  apt "$@" -o Dir::Cache::archives="$archives" install -y --no-install-recommends --download-only \
    $(missing) || return 1
  compgen -G "$archives/*.deb" > /dev/null || return 1
  # only the older file of the same package goes: the folder is cached, and must hold all that a new runner needs
  local file
  for file in "$archives"/*.deb; do
    rm -f "$folder/$(basename "${file%%_*}")"_*.deb
  done
  cp "$archives"/*.deb "$folder"/ && install_files
}

if [ -z "$(missing)" ]; then
  echo "All packages are on this machine already."
  exit 0
fi
echo "Missing:" $(missing)
work=$(mktemp -d)
chmod 755 "$work"
archives=$work/archives
mkdir "$work/none" && : > "$work/none/list"

echo "Trying the kept files"
install_files && exit 0
echo "Trying the package lists of this machine"
download && exit 0
for mirror in "${mirrors[@]}"; do
  echo "Trying the package lists of $mirror"
  mkdir -p "$work/lists/partial"
  printf 'deb [arch=amd64 signed-by=/usr/share/keyrings/ubuntu-archive-keyring.gpg] %s %s %s\n' \
    "$mirror" noble "$components" "$mirror" noble-updates "$components" > "$work/sources.list"
  # its own folder of lists, so that those of the machine stay as they are
  options=(-o Dir::Etc::sourcelist="$work/sources.list" -o Dir::Etc::sourceparts=- -o Dir::State::lists="$work/lists"
           -o Dir::Cache::pkgcache= -o Dir::Cache::srcpkgcache= -o Acquire::Languages=none
           -o Acquire::IndexTargets::deb::DEP-11::DefaultEnabled=false
           -o Acquire::IndexTargets::deb::CNF::DefaultEnabled=false)
  # an update that misses a list only warns; asked this way it fails
  apt "${options[@]}" -o APT::Update::Error-Mode=any update && download "${options[@]}" && exit 0
  sudo rm -rf "$work/lists"
done
echo "::error::Ubuntu packages could not be installed; still missing:" $(missing)
exit 1
