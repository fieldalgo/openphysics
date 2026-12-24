# Fixed

## English

- `simcase`: **`em.cavity3d` warns when the mesh is too coarse for its modes.** With two or three cells an axis the quality factor of a box with conducting walls was off by up to 88 % in silence. A run now reports `W-WAVELENGTH-MESH` below 6 cells per wavelength in the material with a conducting wall, or 3 without, and names counts to try; `--strict` stops on it, and `physics.<name>.accept` acknowledges it. On 381 new boxes no error over 5 % stays silent. No result changes. [Is the mesh fine enough?](docs/packages/simcase/cavity3d.md#is-the-mesh-fine-enough).

## 한국어

- `simcase`: **`em.cavity3d`가 모드에 비해 거친 메시를 경고합니다.** 축마다 두세 칸이면 도체 벽 상자의 Q가 말없이 88 %까지 틀렸습니다. 이제 재료 안 파장당 칸 수가 도체 벽이 있을 때 6, 없을 때 3보다 적으면 `W-WAVELENGTH-MESH`와 시도할 칸 수를 알립니다. `--strict`는 그때 멈추고, `physics.<name>.accept`로 확인합니다. 새 상자 381개에서 5 %를 넘는 오차가 말없이 남는 것은 없습니다. 결과는 바뀌지 않습니다. [메시가 충분히 고운가?](packages/simcase/cavity3d.md#메시가-충분히-고운가).
