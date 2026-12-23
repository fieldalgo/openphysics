# Fixed

## English

- `galerkin.contact2d`: redundant contact pairs (one surface paired twice with the same body) are refused on every processor. The multipliers' matrix is then singular, but rounding decided whether LAPACK met a zero pivot (refused, `singular active-set system: redundant contact constraints`) or only a reciprocal condition number below the working precision (a `LinAlgWarning` and meaningless contact forces). Both count as singular now, and the refusal comes only on the converged sets (`singular active-set system on the converged sets: redundant contact constraints …`, or, when the sets do not settle after a singular system, `singular active-set systems and sets that do not settle: …`): a singular intermediate set takes a least-squares step, so a valid problem whose start set is singular, such as a frictional half model with a symmetry plane, is solved. Non-finite input is refused as such.

## 한국어

- `galerkin.contact2d`: 중복된 접촉쌍(한 표면을 같은 물체와 두 번 짝지음)을 모든 프로세서에서 거절합니다. 그때 승수의 행렬은 특이한데, LAPACK이 0 pivot을 만나는지(거절, `singular active-set system: redundant contact constraints`) 아니면 역조건수가 작업 정밀도보다 작다는 경고(`LinAlgWarning`)만 내고 뜻 없는 접촉력을 돌려주는지가 반올림에 달려 있었습니다. 이제 둘 다 특이로 보고, 거절은 수렴한 집합에서만 합니다(`singular active-set system on the converged sets: redundant contact constraints …`, 또는 특이한 계를 만난 뒤 집합이 자리잡지 않으면 `singular active-set systems and sets that do not settle: …`). 중간 집합이 특이하면 최소제곱 걸음을 가므로, 시작 집합이 특이한 유효한 문제(예: 대칭면이 있는 마찰 반 모형)도 풉니다. 유한하지 않은 입력은 그 사유로 거절합니다.
