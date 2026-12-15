# Changed

## English

- `simcase`: **`solve_electric3d` builds the conducting sub-mesh's faces with array operations instead of a loop over every tetrahedron face.** Each electric solve finds the exterior faces of the conducting tetrahedra and orients them before galerkin solves. A Python loop over the 4T faces did this with one cross product each, about nine tenths of an electric solve's time. The vectorized version gives the same faces, the same order and the same windings. The solves are bitwise identical: potential, current density, Joule density, electrode currents and powers, with and without an insulating body. A coupled transient Joule run, whose electric solve repeats every iteration, takes about 103 s instead of 451 s (CJ1, 56,089 tetrahedra, 90 iterations). Its electric phase takes 0.95 s per iteration instead of 4.87 s; the iteration counts are unchanged.

## 한국어

- `simcase`: **`solve_electric3d`가 전도 부분 메시의 면을 모든 사면체 면에 대한 반복문 대신 배열 연산으로 만듭니다.** 전기 풀이는 galerkin 풀이 전에 매번 전도 사면체의 외부 면을 찾아 방향을 정합니다. 지금까지는 Python 반복문이 4T개 면마다 외적을 한 번씩 계산했고, 이것이 전기 풀이 시간의 약 9할이었습니다. 벡터화한 판은 같은 면을 같은 순서와 같은 감김 방향으로 만듭니다. 풀이 결과는 비트 단위로 같습니다. 전위, 전류 밀도, Joule 밀도, 전극 전류와 전력이 절연체가 있을 때와 없을 때 모두 같습니다. 반복마다 전기 풀이를 다시 하는 결합 과도 Joule 실행은 451초에서 약 103초로 줄었습니다(CJ1, 사면체 56,089개, 반복 90회). 전기 단계는 반복당 4.87초에서 0.95초로 줄었고, 반복 횟수는 그대로입니다.
