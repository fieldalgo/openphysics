# Fixed

## English

- `galerkin.thermoviscous_acoustics`: **a piston delivers its full volume velocity.** Where a `prescribed_velocity` boundary met a no-slip wall, the shared corner was set to rest, so a piston filling a tube or slit lost the flow of its last element: 8 % in a tube with 4 cells across, 2 % with 16. The drive now keeps its component along the wall there. Results driven by a uniform velocity beside no-slip walls should be recomputed; pressure-driven ones and profiles that vanish at the wall do not change.

## 한국어

- `galerkin.thermoviscous_acoustics`: **피스톤이 부피 속도를 온전히 전달합니다.** `prescribed_velocity` 경계가 점착 벽과 만나는 모서리를 정지로 두었기 때문에, 관이나 슬릿을 채운 피스톤이 마지막 요소의 흐름을 잃었습니다. 가로 요소가 4개인 관에서 8 %, 16개에서 2 %였습니다. 이제 그 모서리에서 벽을 따르는 성분이 남습니다. 점착 벽 옆에서 균일한 속도로 구동한 결과는 다시 계산해야 합니다. 압력으로 구동한 결과와 벽에서 0이 되는 속도 분포의 결과는 바뀌지 않습니다.
