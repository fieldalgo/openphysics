# Added

## English

- `simcase`: **`solve_em_driven3d(doc, mesh)` and `check_em_driven3d(doc, mesh)`.** An `em.driven3d` document is solved on an existing mesh (`build_thermal3d_mesh`'s, or its `mesh3d_from_arrays` read-back), as the other 3D kinds are; the result equals `simcase.run`'s bit for bit (scattering matrix, saved fields and summary apart from timing) on two-port guides at element orders 1 and 2. `check_em_driven3d` refuses as `run` does before any solve. `run` now meshes and calls the same solve, with no numerical change. [em.driven3d](docs/packages/simcase/em_driven3d.md).

## 한국어

- `simcase`: **`solve_em_driven3d(doc, mesh)`와 `check_em_driven3d(doc, mesh)`.** 다른 3D 종류처럼 `em.driven3d` 문서를 있는 메시(`build_thermal3d_mesh`의 메시나 그것을 `mesh3d_from_arrays`로 다시 읽은 것)에서 풉니다. 요소 차수 1과 2의 두 포트 도파관에서 결과가 `simcase.run`의 결과와 비트까지 같습니다(산란 행렬, 저장한 장, 시간을 뺀 요약). `check_em_driven3d`는 풀이 전에 `run`과 똑같이 거부합니다. 이제 `run`은 메싱한 뒤 같은 풀이를 부르며 수치는 바뀌지 않습니다. [em.driven3d](packages/simcase/em_driven3d.md).
