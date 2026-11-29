# Fixed

## English

- `simcase` Studio: **two 3D models that share a component name keep a mesh each.** The server kept the latest mesh per component name only, so two tabs of card 1 ("Via in a layer stack (3D heat)", component `stack3d`) with different `t_ox` evicted each other's mesh and every Run meshed again. Kept meshes are now keyed by (component name, reuse key); the server still keeps four, and the least recently used one (made, answered by **Mesh** or taken by Run) is dropped first. Checks MC8 (mesh A and B, then Run of each starts 0 mesh child processes; 1 before), MC9 (of five meshes the least recently used is dropped, the other four are reused without a process) and MC10 (a dropped mesh's job result answers 410). Routes, their JSON and file formats are unchanged. [3D view, mesh](docs/packages/simcase/studio_3d.md#mesh).

## 한국어

- `simcase` Studio: **구성 요소 이름이 같은 두 3D 모델이 메시를 하나씩 보관합니다.** 서버가 구성 요소 이름마다 마지막 메시만 보관해서, `t_ox`가 다른 카드 1("Via in a layer stack (3D heat)", 구성 요소 `stack3d`)의 두 탭이 서로의 메시를 밀어내고 Run마다 다시 메시했습니다. 이제 보관 메시의 키는 (구성 요소 이름, 재사용 키)입니다. 서버는 여전히 네 개를 보관하고, 가장 오래전에 쓴(만들거나 **Mesh**가 답하거나 Run이 가져간) 메시를 먼저 버립니다. 확인 MC8(A와 B를 메시한 뒤 각각의 Run이 메시 자식 프로세스를 0개 시작, 예전에는 1개), MC9(메시 다섯 개 중 가장 오래전에 쓴 것을 버리고 나머지 네 개는 프로세스 없이 재사용), MC10(버린 메시 작업의 결과는 410). 경로, 그 JSON, 파일 형식은 바뀌지 않습니다. [3D 보기, 메시](packages/simcase/studio_3d.md#메시).
