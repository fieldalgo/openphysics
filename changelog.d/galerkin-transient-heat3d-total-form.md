# Fixed

## English

- `galerkin.solve_transient_heat_3d` refines an interval once in total form, `(M/dt + K) x1 = f + M x0/dt` relative to the references of its end state (with the thermal contact rows), when its increment form rounds above 1e-12 of its heat rates and the end state rounds less, and takes the rates from `K x1`. The first interval from 300 K inside of two solids of k = 1 and 1e8 computed `K s0 + K dT`, each rounding as `eps |K| |dT|`, and balanced only to 1.6e-7 of the throughput with both ends prescribed (2.2e-7 with contact), 3.2e-9 held by convection (3.3e-7 with contact) and 1.4e-9 on a short first step with the stiff end prescribed; every step of those cases now balances to 1.4e-14 (later steps 1.1e-13), and the tests check the first step too. Intervals below the bound keep the increment form bit for bit; a coupled (Joule) step keeps it always. [Transient 3D heat](docs/packages/galerkin/transient_heat3d.md).

## 한국어

- `galerkin.solve_transient_heat_3d`는 구간의 증분형 반올림이 그 열량의 1e-12에 이르고 끝 상태의 반올림이 더 작으면, 그 구간을 끝 상태의 기준에 대한 전체형 `(M/dt + K) x1 = f + M x0/dt`(열접촉 행 포함)로 한 번 보정해 풀고 열량을 `K x1`에서 얻습니다. k = 1과 1e8 두 고체를 내부 300 K에서 시작한 첫 구간은 `K s0 + K dT`를 각각 `eps |K| |dT|`만큼 반올림해 계산해, 양 끝을 고정하면 처리량의 1.6e-7(열접촉 2.2e-7), 대류로 잡으면 3.2e-9(열접촉 3.3e-7), 고전도 끝을 고정한 짧은 첫 단계는 1.4e-9까지만 수지가 맞았습니다. 이제 그 경우들의 모든 단계가 1.4e-14(이후 단계 1.1e-13) 이내이고, 테스트가 첫 단계도 검사합니다. 한계 아래의 구간은 증분형을 비트 단위로 그대로 두고, 결합(Joule) 단계는 항상 증분형입니다. [3D 과도 열](packages/galerkin/transient_heat3d.md).
