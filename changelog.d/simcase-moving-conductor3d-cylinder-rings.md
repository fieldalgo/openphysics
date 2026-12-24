# Added

## English

- `simcase`: **`em.moving_conductor3d` takes `mesh.cylinder_rings`.** The value is `"staggered"` (the default) or `"aligned"`. With `"aligned"`, cylinder sides are sampled with meshloom's `aligned_rings`, so a pipe or rod can translate along its axis. Without the key, the refusal of such a motion names the cylinder and the key. With it, slivers meshloom leaves next to the sides are counted in `W-MESH-SLIVERS` and in the summary. The key is never switched on for the document. [3D moving conductors](docs/packages/simcase/em_moving_conductor3d.md).

## 한국어

- `simcase`: **`em.moving_conductor3d`가 `mesh.cylinder_rings`를 받습니다.** 값은 `"staggered"`(기본값) 또는 `"aligned"`입니다. `"aligned"`이면 원통 옆면을 meshloom의 `aligned_rings`로 표본화해, 관이나 막대가 축 방향으로 병진할 수 있습니다. 키가 없으면 그런 운동의 거부 메시지가 원통과 이 키를 알려 줍니다. 키를 쓰면 meshloom이 옆면 곁에 남긴 sliver를 `W-MESH-SLIVERS`와 요약에서 셉니다. 이 키가 문서 대신 켜지는 일은 없습니다. [3D 이동 도체](packages/simcase/em_moving_conductor3d.md).
