# Changed

## English

- `simcase`: **2D meshes no longer depend on the CPU's SIMD level.** Region meshes, mode cross-sections and the 3D heat footprint plate are meshed with meshine's `candidate_order="stable"` (`simcase.mesh_limits.MESH_ORDER`), not `"legacy"`. With legacy, NumPy's sort put equal-radius refinement candidates in an order that followed the SIMD level: 189 of the 902 meshing tests of `tests/simcase` and `tests/sipi` meshed differently with AVX-512 and with AVX2 only. With stable, none did (also none of 80 slow tests). Meshes with tied candidates change: 396 of those tests now mesh differently than before, all within their registered tolerances except the four checks re-registered alongside this change. The waveguide tutorial's "window x2" line now prints 2.44390 (was 2.44377), and its text no longer quotes a window effect that differed between meshes of the same density. [meshine](docs/packages/meshine/overview.md), [waveguide tutorial](docs/packages/simcase/waveguide_tutorial.md).

## 한국어

- `simcase`: **2D 메시가 더 이상 CPU의 SIMD 수준에 따라 달라지지 않습니다.** 영역 메시, 모드 단면, 3D 열 바닥판을 meshine의 `"legacy"`가 아닌 `candidate_order="stable"`로 만듭니다(`simcase.mesh_limits.MESH_ORDER`). legacy에서는 NumPy 정렬이 반지름이 같은 세분 후보를 SIMD 수준에 따른 순서로 놓았습니다. 그래서 `tests/simcase`와 `tests/sipi`에서 메시를 만드는 시험 902개 중 189개가 AVX-512와 AVX2 전용에서 다른 메시를 만들었습니다. stable에서는 하나도 없었습니다(느린 시험 80개도 없음). 동률 후보가 있는 메시는 바뀝니다. 그 시험 중 396개가 예전과 다른 메시를 만들며, 이 변경과 함께 다시 등록한 점검 네 개를 빼면 모두 등록 허용치 안입니다. 도파로 튜토리얼의 "window x2" 줄은 이제 2.44390(예전 2.44377)을 출력합니다. 본문도 같은 밀도의 메시끼리 달랐던 창 효과 값을 더 이상 인용하지 않습니다. [meshine](packages/meshine/overview.md), [도파로 튜토리얼](packages/simcase/waveguide_tutorial.md).
