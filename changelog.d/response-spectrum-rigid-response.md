# Added

## English

- `galerkin`, `simcase`: **a response spectrum can add the parts of the modes that move with the base with their signs.** `rigid_response: "lindley_yow"` in `mechanics.response_spectrum3d` and `solve_response_spectrum_3d` separates each mode into a rigid part, the zero-period acceleration over its spectral acceleration, and a periodic part (NRC Regulatory Guide 1.92). The key needs a zero-period acceleration above 0, and without it nothing changes. New `rigid_response_coefficient`; `combine_modal_responses` takes it. Against time histories with two flat design spectra, 402 of 564 runs were more than 10 % too small without it and 16 with it. Several modes far below the peak of the spectrum are not covered.
- `W-RIGID-MODES` now compares with that combination, so it also tells of modes that move only partly with the base, and it asks for the key. The shipped example `response_spectrum_cantilever` has the key: its base shear is 176.5 N instead of 153.1 N.

## 한국어

- `galerkin`, `simcase`: **응답 스펙트럼에서 모드가 바닥과 함께 움직이는 부분을 부호대로 더할 수 있습니다.** `mechanics.response_spectrum3d`와 `solve_response_spectrum_3d`의 `rigid_response: "lindley_yow"`는 모드마다 강체 부분(영주기 가속도를 그 모드의 스펙트럼 가속도로 나눈 몫)과 주기 부분을 나눕니다(NRC Regulatory Guide 1.92). 이 키에는 0보다 큰 영주기 가속도가 있어야 하고, 키가 없으면 아무것도 바뀌지 않습니다. 새 `rigid_response_coefficient`를 `combine_modal_responses`도 받습니다. 평평한 설계 스펙트럼 둘을 시간 이력과 견주면 실행 564개 가운데 402개가 10 % 넘게 작았고, 키를 쓰면 16개입니다. 스펙트럼의 정점보다 훨씬 낮은 모드가 여럿인 경우는 다루지 못합니다.
- `W-RIGID-MODES`는 이제 그 조합과 견줍니다. 그래서 일부만 바닥과 함께 움직이는 모드도 알리고, 이 키를 쓰라고 합니다. 함께 배포하는 예제 `response_spectrum_cantilever`는 이 키를 씁니다. 밑면 전단이 153.1 N에서 176.5 N이 되었습니다.
