# Fixed

## English

- `simcase`: **checking a version 1 2D geometry for dropped features no longer re-evaluates the component once per covered feature.** For each feature that later features cover, the region readers evaluated the whole component again with the features up to it. The cost grew with the cube of the feature count: `/api/multiphysics/validate` took 32 s for 300 copies of a rectangle and 392 s for 1000, in a 102 KB document. Each covered feature's own area is now read from that feature alone in the domain, once per distinct shape. A rectangle inside the domain needs no evaluation at all, since it owns its width times its height. Those 300 and 1000 copies take 0.56 s and 1.9 s, and the dropped features, diagnostics and words are unchanged. The heat, transient, Joule, electric and mechanics region readers share the check.

## 한국어

- `simcase`: **버전 1 2D 형상의 떨어진 피처 확인이 더는 덮인 피처마다 구성 요소를 다시 계산하지 않습니다.** 영역 읽기는 나중 피처가 덮는 피처마다 그 피처까지의 피처로 구성 요소 전체를 다시 계산했습니다. 비용은 피처 수의 세제곱으로 늘었습니다: 102 KB 문서에서 `/api/multiphysics/validate`가 사각형 300개 복사본에 32초, 1000개에 392초가 걸렸습니다. 이제 덮인 피처의 자기 면적은 영역 안의 그 피처 하나로, 서로 다른 모양마다 한 번 읽습니다. 영역 안의 사각형은 폭 × 높이를 가지므로 계산이 필요 없습니다. 같은 300개와 1000개 복사본은 0.56초와 1.9초가 걸리며, 떨어진 피처, 진단, 말은 그대로입니다. 열, 과도, Joule, 전기, 역학 영역 읽기가 이 확인을 함께 씁니다.
