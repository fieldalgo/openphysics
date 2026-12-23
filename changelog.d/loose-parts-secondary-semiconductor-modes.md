# Fixed

## English

- `solve_secondary_current_distribution` and the document `electrochemistry.secondary2d` refuse a separate part of the electrolyte whose potential nothing sets, and `solve_drift_diffusion` a separate insulator without a contact. They read 0 V, or failed as singular, depending on the node numbers.
- Structural modes, random vibration and response spectra in 3D name a part that hangs on the rest along a line or at a point as the reason of the refusal. They named the eigenvalues or the residual.

## 한국어

- `solve_secondary_current_distribution`과 문서 `electrochemistry.secondary2d`가 전위를 정하는 것이 없는 전해질의 떨어진 부분을, `solve_drift_diffusion`이 접촉이 없는 떨어진 절연체를 거부합니다. 절점 번호에 따라 0 V를 돌려주거나 특이하다며 멈추었습니다.
- 3D 고유진동, 무작위 진동, 응답 스펙트럼이 나머지에 선이나 점으로 매달린 부분을 거부의 까닭으로 말합니다. 전에는 고윳값이나 잔차를 까닭으로 들었습니다.
