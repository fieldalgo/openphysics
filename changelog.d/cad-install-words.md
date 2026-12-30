# Changed

## English

- Studio and simcase say how to install a missing CAD worker or 3D mesher:
  `pip install "openphysics[cad]"`, where they said to build it from source or
  to install the worker wheel built from the same commit. The documentation, the
  CAD worker's notices and the release check say the same: meshloom and the CAD
  worker are released as platform wheels and come with `openphysics[cad]`, and a
  release tag is refused while a page still says either is not on PyPI.

## 한국어

- Studio와 simcase가 CAD 작업기나 3D 메셔가 없을 때 설치 방법을
  `pip install "openphysics[cad]"`로 알려 줍니다. 전에는 소스에서 빌드하거나 같은
  커밋으로 지은 작업기 휠을 설치하라고 했습니다. 문서, CAD 작업기의 고지, 릴리스 검사도
  같게 말합니다. meshloom과 CAD 작업기는 플랫폼 휠로 릴리스되어 `openphysics[cad]`로
  설치되며, 어느 쪽이든 PyPI에 없다고 말하는 문서가 남아 있으면 릴리스 태그를 거부합니다.
