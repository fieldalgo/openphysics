# Fixed

## English

- `simcase`: `em.cavity3d` takes two wall names that share faces when they give them the same conductivity, and magnetic walls named twice; two different conductivities on a face stay refused. `piezoelectric.harmonic3d` and `piezoelectric.modes3d` name both boundaries that share a face and how to write them, where two selections ended in the solver's "tagged more than once".

## 한국어

- `simcase`: `em.cavity3d`가 면을 함께 쓰는 두 벽 이름이 같은 전도도를 주면 받고, 두 번 부른 자기 벽도 받습니다. 한 면에 준 서로 다른 두 전도도는 계속 거절합니다. `piezoelectric.harmonic3d`와 `piezoelectric.modes3d`는 면을 함께 쓰는 두 경계의 이름과 고쳐 쓰는 법을 알려 줍니다. 전에는 선택 이름 둘이 겹치면 풀이기의 말 "tagged more than once"로 끝났습니다.
