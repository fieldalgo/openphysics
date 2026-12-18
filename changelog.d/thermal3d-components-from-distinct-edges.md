# Changed

## English

- `galerkin`: **the steady 3D heat solve finds its connected components from each node pair once.** The components that place the reference temperatures were found from the six edge rows of every tetrahedron; they are now found from each pair of nodes that share a tetrahedron once, about a fifth of the rows on a box mesh. The components, their labels and the results are the same. [Assembly memory](docs/packages/galerkin/thermal3d.md#assembly-memory).

## 한국어

- `galerkin`: **정상 3D 열 풀이가 연결 성분을 절점 쌍 하나씩에서 찾습니다.** 기준 온도를 정하는 성분을 사면체마다 모서리 여섯 행에서 찾던 것을, 사면체를 공유하는 절점 쌍 하나씩에서 찾습니다. 상자 메시에서 행은 약 5분의 1입니다. 성분·번호·결과는 같습니다. [조립 메모리](packages/galerkin/thermal3d.md#조립-메모리).
