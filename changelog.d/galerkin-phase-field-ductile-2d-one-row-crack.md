# Fixed

## English

- `galerkin`: the brittle–ductile engine's closing check of a yielded band also sees a crack held on one node row, the usual way to hold one. The first rule read the strain trace over triangles with three broken nodes, which a one-row crack does not have; on a 48-cell plate such a crack pressed shut was reported open (36 % and 203 % "too large"). The net opening S = Σ A (n·ε·n) / Σ A |n·ε·n| of the total strain replaces it: on 38 cases (32 to 64 cells, one and two rows, edge, through, inner and slanted cracks, pressed, slid, pulled, unloaded, pressed then opened) S is −0.50 or below on every crack pressed while loaded and +0.56 or above on every one opened or unloaded from opening. Cracks pulled and unloaded no longer warn closing from the residual compression of the band's elastic strain. The closing warning of this engine no longer advises split "spectral", which it refuses. [Brittle–ductile phase-field fracture](docs/packages/galerkin/phase_field_ductile2d.md#the-band-checks-of-a-yielded-band).

## 한국어

- `galerkin`: 취성–연성 엔진의 항복한 띠 닫힘 검사가 균열을 잡는 보통 방법인, 절점 한 줄에 잡은 균열도 봅니다. 첫 규칙은 세 절점이 모두 부서진 삼각형의 변형률 대각합을 읽었는데, 한 줄 균열에는 그런 삼각형이 없습니다. 48 칸 판에서 그런 균열이 눌려 닫혔을 때 열린 것으로 보고되었습니다("너무 큼" 36 %, 203 %). 전체 변형률의 순 벌어짐 S = Σ A (n·ε·n) / Σ A |n·ε·n|이 그것을 대신합니다: 38가지 경우(32–64 칸, 한 줄과 두 줄, 가장자리, 관통, 안쪽, 기울어진 균열, 누름, 미끄러짐, 당김, 하중 뺌, 누른 뒤 엶)에서 S는 하중을 받으며 눌린 모든 균열에서 −0.50 이하, 열리거나 벌린 뒤 하중을 뺀 모든 균열에서 +0.56 이상입니다. 당긴 뒤 하중을 뺀 균열은 띠의 탄성 변형률에 남은 압축으로 닫힘을 경고하지 않습니다. 이 엔진의 닫힘 경고는 이 엔진이 거부하는 분할 "spectral"을 더 이상 권하지 않습니다. [상장 취성–연성 파괴](packages/galerkin/phase_field_ductile2d.md#항복한-띠의-띠-검사).
