# Fixed

## English

- `simcase` Studio: **the one correction of a failed balance check holds one factorization at a time and keeps the first refusal.** `LinearElastic3D` drops its first operator before it builds the corrected one and solves every later temperature with the corrected one (a plate of 123,615 unknowns peaked at 1,247 MB, against 2,067 MB holding both). An error of galerkin's own checks inside the corrected solve gives the balance refusal, as before the correction. The correction is also what thin parts need: a steel plate 50 x 10 x 1 mm at Poisson's ratio 0.3 left 3.09e-9 of its work under its own weight alone and 1.27e-9 heated through its thickness, both now corrected and passed. New tests cover both, `LinearElastic3D` and a corrected solution that still fails.

## 한국어

- `simcase` Studio: **실패한 평형 검사의 한 번 보정은 분해를 하나만 쥐고, 처음의 거부를 지킵니다.** `LinearElastic3D`는 보정한 연산자를 만들기 전에 처음 연산자를 버리고, 그 뒤의 모든 온도를 보정한 연산자로 풉니다(미지수 123,615개의 판은 둘을 쥘 때 2,067 MB, 이제 1,247 MB가 최고였습니다). 보정한 풀이 안에서 galerkin 자체 검사가 실패하면 보정 전처럼 평형 거부가 됩니다. 얇은 부품에도 이 보정이 필요합니다. 푸아송 비 0.3인 50 x 10 x 1 mm 강판은 자중만으로 일의 3.09e-9, 두께 방향 가열로 1.27e-9를 남겼고, 둘 다 이제 보정되어 통과합니다. 새 시험은 둘과 `LinearElastic3D`, 그리고 보정해도 실패하는 해를 다룹니다.
