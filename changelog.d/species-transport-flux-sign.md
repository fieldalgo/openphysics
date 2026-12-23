# Fixed

## English

- galerkin, simcase: **the documented sign of a diffusive species flux** is now `n·D∇c` with n the outward normal, positive into the body. The pages and the docstring of `galerkin.species_transport` and `species.transport2d` wrote `−n·D∇c`; the code was right.

## 한국어

- galerkin, simcase: **화학종 확산 플럭스의 문서 부호를 고쳤습니다.** 이제 `n·D∇c`(n은 바깥 법선)이며 물체 안쪽이 양입니다. `galerkin.species_transport`와 `species.transport2d`의 문서와 docstring은 `−n·D∇c`로 적었습니다. 코드는 맞았습니다.
