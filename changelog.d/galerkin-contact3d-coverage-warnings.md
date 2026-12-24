# Fixed

## English

- galerkin: **large-sliding 3D contact warns when the slave surface does not resolve a contact, and for turned bodies.** The large-sliding 3D solvers raise `MissedContactWarning` when a master surface lies inside the slave body away from every active slave node (a rigid sphere pressed into a block with slave faces of 2.5 contact radii came out with no force and no word), and `CoarseContactWarning` for a contact patch of fewer than five active nodes, as the small-sliding solvers already did with their own check. The large-sliding solvers, which are linear in the strain, raise `ContactRotationWarning` for a body turned by more than 0.005 rad (a rolled wheel: normal force +31 % at 0.1 rad); the page states that the 3D tangential force of rolling is not usable. Two blocks whose mesh lines coincide, which stopped the large-sliding solve in its first step, now settle on a fixed clip topology, accepted only after a check on the topology clipped again; steps that settled before are bit-identical. [Limits](docs/packages/galerkin/contact3d.md#limits).

## 한국어

- galerkin: **대미끄러짐 3D 접촉은 slave 면이 접촉을 나타내지 못하면, 그리고 도는 물체를 경고합니다.** 대미끄러짐 3D 풀이기는 master 면이 모든 활성 slave 노드에서 떨어진 곳에서 slave 몸체 안에 있으면 `MissedContactWarning`을 냅니다(접촉 반지름 2.5배의 slave 면을 가진 블록에 누른 강체 구는 힘도 말도 없이 끝났음). 활성 노드가 다섯 개보다 적은 접촉 조각에는 `CoarseContactWarning`을 냅니다. 작은 미끄럼 풀이기는 이미 자기 점검으로 그렇게 했습니다. 변형률에 선형인 대미끄러짐 풀이기는 0.005 rad보다 더 돈 물체에 `ContactRotationWarning`을 냅니다(굴린 바퀴: 0.1 rad에서 법선력 +31 %). 페이지는 3D 구름의 접선력을 쓸 수 없다고 적습니다. 메시 선이 겹쳐 대미끄러짐 풀이가 첫 단계에서 멈추던 두 블록은 이제 고정한 자르기 위상에서 자리 잡고, 다시 자른 위상에서의 점검을 거친 뒤에만 받아들입니다. 전에 자리 잡던 단계는 비트까지 같습니다. [한계](packages/galerkin/contact3d.md#한계).
