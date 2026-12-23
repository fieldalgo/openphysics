# Fixed

## English

- `galerkin.contact2d`: redundant contact pairs (one surface paired twice with the same body) are refused on every processor. The multipliers' matrix is then singular, but rounding decided whether LAPACK met a zero pivot (refused, `singular active-set system: redundant contact constraints`) or only a reciprocal condition number below the working precision (a `LinAlgWarning` and meaningless contact forces). Both are the refusal now.

## 한국어

- `galerkin.contact2d`: 중복된 접촉쌍(한 표면을 같은 물체와 두 번 짝지음)을 모든 프로세서에서 거절합니다. 그때 승수의 행렬은 특이한데, LAPACK이 0 pivot을 만나는지(거절, `singular active-set system: redundant contact constraints`) 아니면 역조건수가 작업 정밀도보다 작다는 경고(`LinAlgWarning`)만 내고 뜻 없는 접촉력을 돌려주는지가 반올림에 달려 있었습니다. 이제 둘 다 거절합니다.
