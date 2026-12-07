# Added

## English

- `galerkin`: **radiation between surfaces past one convex obstacle.** A closed `enclosure_radiation` cavity may now hold one convex obstacle strictly inside its convex wall (for example a heated cylinder inside a ring), and an open arrangement may be the outlines of two separate convex bodies. View factors use crossed strings on the mutually visible parts and the exact visible-interval integral where the obstacle may shadow a pair. Two or more obstacles, three or more bodies and non-convex outlines are refused. Verified by closure and reciprocity, an independent direct double integral with a visibility indicator, the concentric-cylinder closed form and scikit-fem. [View factors past an obstacle](docs/packages/galerkin/thermal_radiation.md#view-factors-past-an-obstacle).

## 한국어

- `galerkin`: **볼록 장애물 하나 너머의 면 사이 복사.** 닫힌 `enclosure_radiation` 공동이 볼록 벽 안에 완전히 들어간 볼록 장애물 하나(예: 고리 안의 가열 원통)를 가질 수 있고, 열린 배치가 서로 떨어진 볼록 물체 둘의 윤곽일 수 있습니다. 시야 인자는 서로 보이는 부분에 대한 crossed strings와, 장애물이 가릴 수 있는 쌍에 대한 정확한 가시 구간 적분으로 구합니다. 장애물 둘 이상, 물체 셋 이상, 비볼록 윤곽은 거부합니다. 닫힘·상반성, 가시 지시 함수를 쓴 독립 직접 이중 적분, 동심 원통 닫힌 꼴, scikit-fem으로 검증했습니다. [장애물 너머의 시야 인자](packages/galerkin/thermal_radiation.md#장애물-너머의-시야-인자).
