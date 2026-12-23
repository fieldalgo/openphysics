# Changed

## English

- `galerkin`, `simcase`: **3D contact no longer returns a force of 0 when the mesh misses the contact.** A rigid sphere pressed 5 µm into a block between the nodes of a 2 mm mesh gave 0 N, against 3.66 N of Hertz, without a word. A pair without an active node whose surfaces overlap mostly because of the load is now refused with a `MissedContactError` (`E-DOMAIN` in `mechanics.contact3d` documents); other overlaps without a force, such as a drawn gap that is closed by a little more than its size, give a `MissedContactWarning` (`W-CONTACT-MISSED`). Results that are returned are unchanged. [Limits](docs/packages/galerkin/contact3d.md#limits).

## 한국어

- `galerkin`, `simcase`: **메시가 접촉을 놓쳤을 때 3D 접촉이 더는 힘 0을 돌려주지 않습니다.** 강체 구를 2 mm 메시의 노드 사이에 5 µm 누르면 Hertz 값 3.66 N 대신 0 N이 나왔고 아무 말이 없었습니다. 능동 노드가 없는데 주로 하중 때문에 면이 겹친 짝은 이제 `MissedContactError`(`mechanics.contact3d` 문서에서는 `E-DOMAIN`)로 거부하고, 그 밖에 힘 없이 겹치면(예: 그려 둔 틈보다 조금 더 닫은 경우) `MissedContactWarning`(`W-CONTACT-MISSED`)을 냅니다. 돌려주는 결과는 바뀌지 않습니다. [한계](packages/galerkin/contact3d.md#한계).
