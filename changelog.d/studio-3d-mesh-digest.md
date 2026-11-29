# Fixed

## English

- `simcase`: **Studio 3D tells two runs' meshes apart by the mesh itself.** A run record's `values.mesh` now holds `digest`, the server's SHA-256 of the mesh's node coordinates, tetrahedra and regions. This is an optional key: no session or project version changes, and older Studios read the files. The run page's *Run 1 has a different mesh: …*, Compare's *Different meshes (…)* line and its notice now appear only for different meshes, and Compare draws the surface ΔT only on the same one. A selection added between two runs (another mesh key, the same 6,774 tetrahedra) said *Run 1 has a different mesh: 6,774 tetrahedra (this run 6,774).* and drew no ΔT; now it draws the ΔT. For a run kept without a digest, an equal mesh key means the same mesh and other counts mean another one. Otherwise Compare draws no ΔT and says *The older run has no mesh digest, so Studio cannot tell whether the two meshes are the same; Recompute it to settle this.* [Compare](docs/packages/simcase/workspace.md#3d-models-experimental).

## 한국어

- `simcase`: **Studio 3D가 두 실행의 메시를 메시 자체로 구별합니다.** 실행 기록의 `values.mesh`에 이제 `digest`, 즉 서버가 메시의 노드 좌표·사면체·영역으로 만든 SHA-256이 들어 있습니다. 선택적 키이므로 세션과 프로젝트 버전은 바뀌지 않고, 이전 Studio도 파일을 읽습니다. 실행 페이지의 *Run 1 has a different mesh: …*, Compare의 *Different meshes (…)* 줄과 알림은 이제 메시가 다를 때만 나오고, Compare는 같은 메시에서만 면 ΔT를 그립니다. 두 실행 사이에 선택을 더하면(메시 키는 다르고 사면체는 같은 6,774개) *Run 1 has a different mesh: 6,774 tetrahedra (this run 6,774).*라고 말하고 ΔT를 그리지 않았는데, 이제 ΔT를 그립니다. 다이제스트 없이 보관된 실행은 메시 키가 같으면 같은 메시, 개수가 다르면 다른 메시입니다. 그 밖에는 Compare가 ΔT를 그리지 않고 *The older run has no mesh digest, so Studio cannot tell whether the two meshes are the same; Recompute it to settle this.*라고 말합니다. [Compare](packages/simcase/workspace.md#3d-모델실험적).
