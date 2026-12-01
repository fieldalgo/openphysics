# Fixed

## English

- `simcase`: **The refusals of a version 1 component that a flat geometry block cannot express carry a path.** "void (material null) needs the stage 2 engine", "a flat block has no axisymmetric form", "a flat block compiled from a component has no background element_size", "merged regions need the stage 2 hand-off" and "finalize 'imprint' needs the stage 2 engine" had the path `""`; they now name the null `material`, the component's `dimension`, the background's `element_size`, the feature's `region` and the component's `finalize`. Code (`E-CONTRACT`) and words are unchanged.
- `simcase`: **"this document declares N physics …" is refused at `physics`.** The one-physics rule of the single-physics kinds had the path `""`; code and words are unchanged.

## 한국어

- `simcase`: **평면 지오메트리 블록으로 표현할 수 없는 버전 1 구성 요소의 거부에 경로가 붙습니다.** "void (material null) needs the stage 2 engine", "a flat block has no axisymmetric form", "a flat block compiled from a component has no background element_size", "merged regions need the stage 2 hand-off", "finalize 'imprint' needs the stage 2 engine"는 경로가 `""`였는데, 이제 각각 null인 `material`, 구성 요소의 `dimension`, 배경의 `element_size`, 피처의 `region`, 구성 요소의 `finalize`를 가리킵니다. 코드(`E-CONTRACT`)와 문구는 그대로입니다.
- `simcase`: **"this document declares N physics …"는 `physics`에서 거부됩니다.** 단일 물리 종류의 물리 하나 규칙은 경로가 `""`였으며, 코드와 문구는 그대로입니다.
