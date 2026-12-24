# Added

## English

- `simcase`: **the result files of `em.driven3d` and `em.cavity3d` say which region each tetrahedron is in.** `fields.npz` gains `tetrahedron_regions` and `region_names`, `summary.json` gains `region_names`, and the exported VTU gains the cell data `tetrahedron_regions`, so that the materials can be told apart. Every array saved before is unchanged, and files without the regions export as before. [em.driven3d](docs/packages/simcase/em_driven3d.md), [em.cavity3d](docs/packages/simcase/cavity3d.md).

## 한국어

- `simcase`: **`em.driven3d`와 `em.cavity3d`의 결과 파일이 사면체마다의 영역을 담습니다.** `fields.npz`에 `tetrahedron_regions`와 `region_names`, `summary.json`에 `region_names`, 내보낸 VTU에 셀 데이터 `tetrahedron_regions`가 더해져 재료를 가를 수 있습니다. 전부터 저장하던 배열은 그대로이고, 영역이 없는 파일도 전처럼 내보냅니다. [em.driven3d](packages/simcase/em_driven3d.md), [em.cavity3d](packages/simcase/cavity3d.md).
