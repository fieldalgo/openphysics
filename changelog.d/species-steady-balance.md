# Fixed

## English

- `galerkin`, `simcase`: **a steady species run on a mesh with very flat elements is no longer returned before it balances.** The rows of such elements set the scale of the residual, so a state far from the solution could meet it: an inflow of 1e-13 came back beside a consumption of 4.5e-4, without a word, because the check after the solve allowed for a hundredth of D c. Newton now goes on until what is unaccounted for is below 1e-5 of what the species takes in or makes, and the check compares with that; its refusal now names both causes, a level that nothing fixes and very flat elements. 842 documents on meshes made by simcase keep their bits, in the same time. [Page](docs/packages/galerkin/species_transport.md#solution).

## 한국어

- `galerkin`, `simcase`: **아주 납작한 요소가 있는 메시의 정상 화학종 풀이를 수지가 맞기 전에 끝내지 않습니다.** 그런 요소의 행이 잔차의 척도를 정하므로, 답과 먼 상태가 기준을 만족할 수 있었습니다. 소비가 4.5e-4인데 유입이 1e-13인 답이 아무 말 없이 돌아왔고, 풀이 뒤의 검사는 D c의 100분의 1까지 봐주어 거부하지 않았습니다. 이제 셈에서 빠진 양이 화학종이 드나드는 양의 1e-5 아래로 내려갈 때까지 Newton을 더 풀고, 검사도 그 양에 견줍니다. 거부의 말은 까닭 둘(아무것도 정하지 않는 수준, 아주 납작한 요소)을 모두 알립니다. simcase가 만든 메시의 문서 842개는 비트까지 같고 시간도 같습니다. [문서](packages/galerkin/species_transport.md#풀이).
