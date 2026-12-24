# Added

## English

- `galerkin`: **3D eddy-current solves warn about boundary faces that lie on other boundary faces without sharing their nodes.** Two bodies meshed with their own nodes on a common face leave it on the boundary twice. The solve then sees a gap with n × H = 0 on both sides. `solve_eddy_current_3d` (every ω, with or without motion), `solve_transient_eddy_current_3d` and `solve_circuit_eddy_current_3d` raise `CoincidentBoundaryFacesWarning` with the number of faces, the regions on their two sides and their bounding box. It is a warning, not a refusal, and the results do not change. Two copper bars in a 50 Hz field lose 36.6 mW with shared nodes and 27.1 mW with the joint split; a 1 µm air gap gives 32.9 mW and no warning. Faces triangulated differently on the two sides are not found. The check's cost is 0.37 % of the simcase builder on a 136,325-tetrahedron sphere. On a structured TEAM 30a mesh it is 36 % of that mesh's 0.18 s builder: registered, not met (5 %). [3D eddy currents](docs/packages/galerkin/eddy_current_3d.md#boundary-faces-that-share-no-nodes).

## 한국어

- `galerkin`: **3D 와전류 풀이가 절점을 공유하지 않고 다른 경계면 위에 놓인 경계면을 경고합니다.** 맞닿은 두 몸을 공통 면에서 각자의 절점으로 메시하면 그 면이 경계에 두 번 남습니다. 그러면 풀이는 양쪽이 n × H = 0인 틈을 봅니다. `solve_eddy_current_3d`(모든 ω, 운동이 있든 없든), `solve_transient_eddy_current_3d`, `solve_circuit_eddy_current_3d`가 면의 개수, 양쪽 영역, 경계 상자와 함께 `CoincidentBoundaryFacesWarning`을 냅니다. 거부가 아닌 경고이고 결과는 바뀌지 않습니다. 50 Hz 장 속의 두 구리 막대는 절점을 공유하면 36.6 mW, 이음을 쪼개면 27.1 mW를 잃습니다. 1 µm 공기 틈은 32.9 mW이고 경고가 없습니다. 양쪽 삼각분할이 다른 면은 찾지 못합니다. 검사 비용은 사면체 136,325개 구에서 simcase 생성기의 0.37 %입니다. 구조 TEAM 30a 메시에서는 그 메시의 0.18 s 생성기의 36 %로 등록, 미충족입니다(5 %). [3D 와전류](packages/galerkin/eddy_current_3d.md#절점을-공유하지-않는-경계면).
