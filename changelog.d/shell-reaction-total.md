# Fixed

## English

- `simcase`: **the summed reaction of a shell was too small.** `reaction_force_total` of a `mechanics.shell3d` document, in the summary and in Studio, left out what the supports take between the corner points of the triangles. The shipped Scordelis-Lo roof gave 14,315 N under a load of 39,269 N, the cylinder panel 160 N under 384 N. It is now the full force, and a run whose supports and loads do not balance warns `W-FORCE-BALANCE`. Displacements, stresses and the array `reaction_force` do not change; plates and frames were right. Do not use the summed reaction of a shell from an earlier version. [Shells](docs/packages/simcase/mechanics_shell.md#results).

## 한국어

- `simcase`: **쉘의 반력 합이 너무 작았습니다.** `mechanics.shell3d` 문서의 `reaction_force_total`은 요약과 Studio에서 삼각형 꼭짓점 사이의 지지가 받는 힘을 빠뜨렸습니다. 배포 예제인 Scordelis-Lo 지붕은 하중 39,269 N에 14,315 N을, 원통 패널은 384 N에 160 N을 냈습니다. 이제 전체 힘이며, 지지와 하중이 맞지 않는 실행은 `W-FORCE-BALANCE`로 경고합니다. 변위와 응력, 배열 `reaction_force`는 바뀌지 않습니다. 판과 뼈대는 맞았습니다. 이전 판에서 얻은 쉘의 반력 합은 쓰지 마십시오. [쉘](packages/simcase/mechanics_shell.md#결과).
