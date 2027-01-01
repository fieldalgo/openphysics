# Added

## English

- Studio CAD: **the words of a contact solve stopped by the study's time limit, and of a second-order contact solve out of memory (version 17).** `contact_time` says how far the solve got (its unknowns, the seconds it ran, how many times it looked for where the bodies press) and what helps: a larger mesh size, fewer bodies in contact, or first order. At second order `contact_memory` now says that the solve does not fit even without a factor, and, when the server lacks PyAMG, that solving without a factor needs it (`pip install pyamg`). A second-order contact record solved without a factor shows its iterations as other iterative solves do. [Studio workspace guide](docs/packages/simcase/workspace.md#frictionless-contact-version-17).

## 한국어

- Studio CAD: **스터디의 시간 한도에 멈춘 접촉 풀이와 메모리가 모자란 2차 접촉 풀이의 문구(버전 17).** `contact_time`은 풀이가 얼마나 갔는지(미지수, 돈 초, 바디가 누르는 곳을 찾은 횟수)와 도움이 되는 일(메시 크기 키우기, 접촉하는 바디 줄이기, 1차)을 말합니다. 2차에서 `contact_memory`는 이제 인수분해 없이도 맞지 않는다고 말하고, 서버에 PyAMG가 없으면 인수분해 없이 풀려면 그것이 필요하다고 말합니다(`pip install pyamg`). 인수분해 없이 푼 2차 접촉 기록은 다른 반복 풀이처럼 반복 횟수를 보입니다. [Studio 작업 공간 안내](packages/simcase/workspace.md#마찰-없는-접촉버전-17).
