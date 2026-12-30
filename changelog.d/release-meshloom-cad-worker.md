# Added

## English

- The release workflow also publishes meshloom and the Studio CAD worker
  (`openphysics-cad-worker`) as platform wheels for Linux x86_64 and aarch64,
  macOS arm64 and x86_64 and Windows x86_64, built by the jobs the wheels
  workflows run. `pip install openphysics` stays as it is; the new
  `openphysics[cad]` extra adds the two programs, the worker pinned to the
  release. Before the upload, every platform installs both from the built
  wheels with Python 3.12 and 3.15 and runs Studio from a STEP file to a
  result. Uploads skip files PyPI already has, so a release stopped part-way is
  finished by re-running the failed jobs of the same run, and `openphysics` is
  uploaded only once PyPI serves every earlier file with the built SHA-256.

## 한국어

- 릴리스 워크플로가 meshloom과 Studio CAD 작업기(`openphysics-cad-worker`)도 Linux
  x86_64·aarch64, macOS arm64·x86_64, Windows x86_64용 플랫폼 휠로 올립니다. 휠은
  휠 워크플로가 쓰는 job으로 만듭니다. `pip install openphysics`는 그대로이고, 새
  `openphysics[cad]` extra가 두 프로그램을 더하며 작업기는 그 릴리스로 고정합니다.
  올리기 전에 모든 플랫폼에서 Python 3.12와 3.15로 빌드한 휠에서 둘을 설치하고
  Studio를 STEP 파일에서 결과까지 돌립니다. 업로드는 PyPI에 이미 있는 파일을
  건너뛰므로, 중간에 멈춘 릴리스는 같은 실행의 실패한 job을 다시 돌려 마치고,
  `openphysics`는 앞서 올린 파일을 PyPI가 모두 빌드한 SHA-256으로 내줄 때만 올립니다.
