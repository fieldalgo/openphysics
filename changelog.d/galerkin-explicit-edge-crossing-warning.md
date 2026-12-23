# Added

## English

- `galerkin`: **explicit dynamics names bodies that pass through each other between their nodes.** Contact between deformable bodies is node-to-face, so two bodies whose edges cross with no node inside the other's faces pass through each other without force. At every output the edges of each paired tag are now checked against the exterior faces of the other tag's body, and a run where such an edge with no formed pair at either end crosses a face deeply (beyond `FIRST_DEPTH` of the face) ends with an `EdgeCrossingWarning` naming the pair, the first output and the most edges at an output. Two beams crossing at right angles in 20 mm cells, the upper one falling through with zero force, now warn; none of the pair tests does. The check costs 0.35 % to 0.45 % of the largest pair runs, 7.2 % of a small run with an output every second step. [Explicit dynamics](docs/packages/galerkin/explicit_dynamics3d.md#use-and-refusals).

## 한국어

- `galerkin`: **양해법 동역학이 절점 사이로 서로를 지나가는 물체를 밝힙니다.** 변형체 사이의 접촉은 절점-면이므로, 상대 면 안에 절점이 없이 모서리가 교차하는 두 물체는 힘 없이 서로를 지나갑니다. 이제 출력마다 짝지은 각 태그의 모서리를 상대 태그 물체의 바깥 면과 비교하며, 양 끝에 형성된 짝이 없는 그런 모서리가 면을 깊이(면의 `FIRST_DEPTH` 너머) 지나는 실행은 짝, 첫 출력, 한 출력에서 가장 많은 모서리 수를 밝히는 `EdgeCrossingWarning`으로 끝납니다. 20 mm 셀로 직각 교차하고 위의 빔이 힘 없이 떨어져 지나가는 두 빔이 이제 경고하며, 짝 시험 가운데 경고하는 것은 없습니다. 점검 비용은 가장 큰 짝 실행의 0.35–0.45 %, 두 단계마다 출력하는 작은 실행의 7.2 %입니다. [양해법 동역학](packages/galerkin/explicit_dynamics3d.md#사용과-거부).
