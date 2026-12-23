#!/usr/bin/env bash
# Install the system libraries the gmsh wheel loads. Usage: install.sh FOLDER, with .deb files kept from an
# earlier run or empty; the files a download brings are left there for the cache.
#
# Only two small files are usually missing (libglu1-mesa and libopengl0, 185 kB), but `apt-get update` fetched
# 15 MB of package lists for them, and on 2026-12-23 a slow mirror did not finish that in 150 s. So, in order,
# until the libraries are there: the kept files, the package lists of the runner image, the lists of noble's main
# only (all four packages are there) from the runner's mirror, the same from Ubuntu's own server. Every step has a time limit.
set -uo pipefail

folder=${1:?folder for the .deb files}
packages=(libglu1-mesa libxrender1 libxcursor1 libxinerama1)
libraries=(libGLU.so.1 libXrender.so.1 libXcursor.so.1 libXinerama.so.1)
mirrors=(${GMSH_LIBRARIES_MIRRORS:-http://azure.archive.ubuntu.com/ubuntu http://archive.ubuntu.com/ubuntu})
limit=${GMSH_LIBRARIES_LIMIT:-75}
mkdir -p "$folder"
folder=$(realpath "$folder")

missing() {
  local library known
  known=$(/sbin/ldconfig -p)
  for library in "${libraries[@]}"; do
    grep -qF "$library " <<< "$known" || echo "$library"
  done
}

apt() {
  sudo timeout -k 5 "$limit" apt-get -o Acquire::Retries=2 -o Acquire::http::Timeout=20 "$@"
}

# From files only: with no package source apt downloads nothing, and it checks the dependencies before it
# changes anything.
install_files() {
  compgen -G "$folder/*.deb" > /dev/null || return 1
  apt -o Dir::Etc::sourcelist="$work/none/list" -o Dir::Etc::sourceparts="$work/none" install -y --no-install-recommends "$folder"/*.deb &&
    [ -z "$(missing)" ]
}

# Download what is missing with the given package lists, then install it.
download() {
  sudo rm -rf "$archives" && mkdir -p "$archives/partial"
  apt "$@" -o Dir::Cache::archives="$archives" install -y --no-install-recommends --download-only \
    "${packages[@]}" || return 1
  compgen -G "$archives/*.deb" > /dev/null || return 1
  rm -f "$folder"/*.deb
  cp "$archives"/*.deb "$folder"/ && install_files
}

if [ -z "$(missing)" ]; then
  echo "All libraries are on this machine already."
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
  printf 'deb [arch=amd64 signed-by=/usr/share/keyrings/ubuntu-archive-keyring.gpg] %s %s main\n' \
    "$mirror" noble "$mirror" noble-updates > "$work/sources.list"
  # its own folder of lists, so that those of the machine stay as they are
  options=(-o Dir::Etc::sourcelist="$work/sources.list" -o Dir::Etc::sourceparts=- -o Dir::State::lists="$work/lists"
           -o Dir::Cache::pkgcache= -o Dir::Cache::srcpkgcache= -o Acquire::Languages=none
           -o Acquire::IndexTargets::deb::DEP-11::DefaultEnabled=false
           -o Acquire::IndexTargets::deb::CNF::DefaultEnabled=false)
  # an update that misses a list only warns; asked this way it fails
  apt "${options[@]}" -o APT::Update::Error-Mode=any update && download "${options[@]}" && exit 0
  sudo rm -rf "$work/lists"
done
echo "::error::Gmsh's system libraries could not be installed; still missing:" $(missing)
exit 1
