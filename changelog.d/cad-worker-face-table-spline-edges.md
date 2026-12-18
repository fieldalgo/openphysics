# Added

## English

- CAD worker: **a face table entry gives `spline_edges`, the number of the face's boundary edges that are B-spline curves, when its surface is a plane, cylinder, cone, sphere or torus and that number is not 0.** The key is left out otherwise, so every other entry is unchanged byte for byte. Parts and assemblies' face tables both carry it. A runner can then confirm that a face whose area it holds to a looser tolerance has such a boundary: in W3 (a STEP part whose top disc was offset), the offset disc, face 84, has 1 and the upper band of the face group 102 has 2; W1, the same part before the offset, has none.

## 한국어

- CAD 작업기: **면이 평면·원기둥·원뿔·구·원환면이고 경계 모서리 가운데 B-스플라인 곡선이 하나 이상이면, 면 표 항목에 그 수를 `spline_edges`로 줍니다.** 0이면 키를 넣지 않으므로, 다른 항목은 바이트까지 그대로입니다. 부품과 조립체의 면 표 모두에 들어갑니다. 러너는 이 키로, 더 느슨한 허용오차로 넓이를 보는 면이 실제로 그런 경계를 가졌는지 확인할 수 있습니다. W3(위 원판을 오프셋한 STEP 부품)에서는 오프셋한 원판인 면 84가 1, 면 그룹 102의 위쪽 띠가 2이고, 오프셋 전 같은 부품인 W1에는 없습니다.
