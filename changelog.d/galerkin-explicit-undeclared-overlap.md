# Added

## English

- `galerkin`: **explicit dynamics names bodies that meet where no contact is declared.** Contact gives force only between declared face tags, so two bodies meeting at a face nobody tagged, or past the edge of the tagged faces, passed through each other without a word (a review saw a final overlap of 8 × 6 mm). `UndeclaredContactWarning` now names a node of one body found, at any step, deeper inside another than a quarter of the nearest face's reference length beyond its starting depth, with no pair holding it; it names both bodies by their regions or face tags, the depth and the step, and comes also when the run ends early. A starting overlap above that is said once. It changes no result. Registered, not met: leaving a body's own nodes out is not caught by any fault test, since they lie on its own surface. Not seen: a body folding onto itself (declare self-contact), a body faster than its thickness per step (a bound is on the page), and crossings between nodes of undeclared faces. [Explicit dynamics](docs/packages/galerkin/explicit_dynamics3d.md#bodies-that-meet-where-no-contact-is-declared).

## 한국어

- `galerkin`: **양해법 동역학이 접촉을 선언하지 않은 곳에서 만나는 물체를 밝힙니다.** 접촉은 선언한 면 태그 사이에서만 힘을 주므로, 아무도 태그하지 않은 면이나 태그한 면의 가장자리 너머에서 만나는 두 물체는 아무 말 없이 서로를 지나갔습니다(검토에서 마지막 겹침 8 × 6 mm). 이제 `UndeclaredContactWarning`이, 어느 단계에서든 한 물체의 절점이 짝에 잡히지 않은 채 다른 물체 안으로 시작 깊이보다 가장 가까운 면의 기준 길이의 4분의 1을 넘게 들어가 있으면 그것을 밝힙니다. 두 물체를 영역이나 면 태그로, 깊이와 단계와 함께 밝히며, 실행이 일찍 끝나도 나옵니다. 그보다 큰 시작 겹침은 한 번 말합니다. 결과는 바꾸지 않습니다. 등록, 미충족: 물체 자신의 절점을 빼는 규칙은 어떤 결함 시험으로도 잡히지 않습니다. 그 절점들은 자기 표면 위에 있기 때문입니다. 보지 못하는 것: 자기 자신 위로 접히는 물체(자기 접촉을 선언하세요), 한 단계에 자기 두께보다 빠른 물체(한계는 페이지에), 선언하지 않은 면의 절점 사이 교차. [양해법 동역학](packages/galerkin/explicit_dynamics3d.md#접촉을-선언하지-않은-곳에서-만나는-물체).
