# Changed

## English

- tests: **meshloom's geometry-defect tests add `prism33`, the G1-P prism set of seed 33.** On it, the points placed clear of unsplit subfacets once fed the refinement they called for, without end. The test checks counts, not time: the mesh passes V1–V3(b), those points number at most half the boundary's points, and there are at most 2,500 volume points. The kernel before those points used 436; it now uses 1,643. The case's point cap is 5,000, not the engine's 200,000, so a runaway ends in the cap's refusal: the kernel without the boundary bound stops there after 24 s.

## 한국어

- tests: **meshloom의 형상 결함 시험에 G1-P 프리즘 묶음 seed 33인 `prism33`을 더했습니다.** 이 입력에서는 나누지 않는 subfacet을 비켜 놓는 점과 그 점이 부른 세분이 끝없이 서로를 키웠습니다. 시험은 시간이 아니라 개수로 확인합니다. 메시가 V1–V3(b)를 통과하고, 그 점이 경계 점 수의 절반 이하이고, 부피 점이 2,500개 이하여야 합니다. 그 점이 생기기 전 커널은 부피 점 436개를 썼고, 지금은 1,643개입니다. 이 사례의 점 상한은 엔진의 200,000이 아니라 5,000이라서, 폭주하면 상한 거부로 끝납니다. 경계 한도가 없는 커널은 24초 뒤 거기서 멈춥니다.
