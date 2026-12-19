# Changed

## English

- `gmshio`: **the `gmsh` extra requires `gmsh<5`.** The gmsh 5.0.0 wheel (PyPI, 2026-12-18) names "AGPLv3+" in its metadata while its `LICENSE.txt` keeps GPL-2.0-or-later with a wider exception; the license check refuses it, and that release is not reviewed. The extra, the install instructions and the "gmsh executable not found" message now ask for `gmsh<5`. The pinned CI wheel (4.15.2) is unchanged. [Third-party software](docs/third-party.md).

## 한국어

- `gmshio`: **`gmsh` extra가 `gmsh<5`를 요구합니다.** gmsh 5.0.0 휠(PyPI, 2026-12-18)은 메타데이터에 «AGPLv3+»를 적었지만 `LICENSE.txt`는 예외가 넓어진 GPL-2.0-or-later로 남아 있습니다. 라이선스 검사가 이를 거부하고, 그 릴리스는 검토하지 않았습니다. extra, 설치 안내, «gmsh executable not found» 문구가 이제 `gmsh<5`를 요구합니다. CI의 고정 휠(4.15.2)은 그대로입니다. [제3자 소프트웨어](third-party.md).
