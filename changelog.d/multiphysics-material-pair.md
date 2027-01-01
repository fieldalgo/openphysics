# Fixed

## English

- A multiphysics document now checks its materials, as written, for properties that no ordinary uniform material has together (`W-MATERIAL-PAIR`). Each entry's view keeps only the properties its physics reads, so a pair that two physics read, one property each, went unseen: a chain of a metal's electrical conductivity and a plastic's thermal conductivity said nothing where its `joule.steady2d` document warns. The warning has the code, path and words of the single-physics document, once however many entries read the material, and `accept` on the value acknowledges it. The results do not change. See [each physics entry is validated by its own kind](docs/packages/simcase/multiphysics_document.md#each-physics-entry-is-validated-by-its-own-kind).

## 한국어

- 다중물리 문서가 이제 재료를 쓴 그대로 검사해, 보통의 균일한 재료가 함께 갖지 않는 물성을 찾습니다(`W-MATERIAL-PAIR`). 항목마다의 뷰는 그 물리가 읽는 물성만 남겨서, 두 물리가 하나씩 읽는 짝은 보이지 않았습니다. 금속의 전기전도도와 플라스틱의 열전도도로 된 사슬은 그 `joule.steady2d` 문서가 경고하는 곳에서 아무 말이 없었습니다. 경고의 코드, 경로, 말은 단일 물리 문서와 같고, 그 재료를 읽는 항목이 몇이든 한 번 나오며, 값의 `accept`로 인정합니다. 결과는 바뀌지 않습니다. [물리 항목마다 그 종류가 검증합니다](packages/simcase/multiphysics_document.md#물리-항목마다-그-종류가-검증합니다)를 보십시오.
