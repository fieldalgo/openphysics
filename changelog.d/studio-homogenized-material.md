# Added

## English

- Studio's 3D model page takes the result of a periodic cell as a material: choose the two files of its results folder under Materials, keep the entry while another document is opened, and add it with Undo. The entry and the refusals are those of `simcase material`. [Materials from a periodic cell](docs/packages/simcase/studio_3d.md#materials-from-a-periodic-cell).
- Studio's 3D model page runs `mechanics.homogenization3d` and `thermal.homogenization3d` documents: the effective tensors, the fields of each unit load, and **Keep as material** for the document opened next. New in Python: `simcase.solve_homogenization3d` and `simcase.check_homogenization3d`. [Periodic cells](docs/packages/simcase/studio_3d.md#periodic-cells).

## 한국어

- Studio의 3D 화면에서 주기 셀의 결과를 재료로 넣을 수 있습니다. 재료 항목에서 결과 폴더의 두 파일을 고르면, 다른 문서를 열어도 남아 있고 실행 취소가 되는 편집으로 넣습니다. 항목과 거부 문장은 `simcase material`과 같습니다. [주기 셀에서 온 재료](packages/simcase/studio_3d.md#주기-셀에서-온-재료).
- Studio의 3D 화면이 `mechanics.homogenization3d`와 `thermal.homogenization3d` 문서를 실행합니다. 유효 텐서와 단위 하중마다의 장을 보여 주고, **Keep as material**로 다음에 여는 문서의 재료로 둡니다. Python에는 `simcase.solve_homogenization3d`와 `simcase.check_homogenization3d`가 생겼습니다. [주기 셀](packages/simcase/studio_3d.md#주기-셀).
