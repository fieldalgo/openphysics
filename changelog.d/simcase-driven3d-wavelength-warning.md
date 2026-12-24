# Fixed

## English

- `simcase`: **`em.driven3d` warns when the mesh is too coarse for its waves.** Nothing checked it: of 60 random guides with a dielectric slab, 52 had scattering parameters off by more than 0.05 in silence, up to 1.4. The run now estimates the phase error from the mesh, in each material, and reports `W-WAVELENGTH-MESH` with a size to try; `--strict` stops on it. On new guides whose slabs fill the cross-section 3 of 36 such errors stay silent, at most 0.056; with a dielectric in a part of it 0.16 can. No scattering matrix changes. [Is the mesh fine enough?](docs/packages/simcase/em_driven3d.md#is-the-mesh-fine-enough).

## 한국어

- `simcase`: **`em.driven3d`가 파에 비해 거친 메시를 경고합니다.** 아무것도 검사하지 않아, 유전체 판이 든 난수 도파관 60개 중 52개의 산란 계수가 말없이 0.05 넘게, 많게는 1.4까지 틀렸습니다. 이제 실행이 재료마다 메시에서 위상 오차를 셈해 `W-WAVELENGTH-MESH`와 시도할 크기를 알리고, `--strict`는 그때 멈춥니다. 판이 단면을 꽉 채운 새 도파관에서는 그런 오차 36개 중 3개가 말없이 남으며 많아야 0.056이고, 유전체가 단면의 일부만 채우면 0.16도 남을 수 있습니다. 산란 행렬은 바뀌지 않습니다. [메시가 충분히 고운가?](packages/simcase/em_driven3d.md#메시가-충분히-고운가).
