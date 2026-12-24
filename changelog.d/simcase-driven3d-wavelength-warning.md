# Fixed

## English

- `simcase`: **`em.driven3d` warns when the mesh is too coarse for its waves.** Nothing checked it: of 60 random guides with a dielectric slab, 52 had scattering parameters off by more than 0.05 in silence, up to 1.4. The run now estimates the error from the jumps of the field between elements and reports `W-WAVELENGTH-MESH` with a size to try; `--strict` stops on it. On 600 new guides with a slab over a part of the width 2 of 143 such errors stay silent, at most 0.088. `scattering_matrix_3d` returns the estimate as `mesh_error`. No scattering matrix changes. [Is the mesh fine enough?](docs/packages/simcase/em_driven3d.md#is-the-mesh-fine-enough).

## 한국어

- `simcase`: **`em.driven3d`가 파에 비해 거친 메시를 경고합니다.** 아무것도 검사하지 않아, 유전체 판이 든 난수 도파관 60개 중 52개의 산란 계수가 말없이 0.05 넘게, 많게는 1.4까지 틀렸습니다. 이제 실행이 요소 사이에서 장이 뛰는 크기로 오차를 셈해 `W-WAVELENGTH-MESH`와 시도할 크기를 알리고, `--strict`는 그때 멈춥니다. 너비의 일부를 채운 판이 든 새 도파관 600개에서는 그런 오차 143개 중 2개가 말없이 남으며 많아야 0.088입니다. `scattering_matrix_3d`는 이 값을 `mesh_error`로 돌려줍니다. 산란 행렬은 바뀌지 않습니다. [메시가 충분히 고운가?](packages/simcase/em_driven3d.md#메시가-충분히-고운가).
