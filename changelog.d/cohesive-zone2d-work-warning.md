# Changed

## English

- galerkin: `solve_cohesive_zone_2d` warns of a load step that breaks the work balance only when it also moves it by more than 5 % of the largest external work so far. A small first step that already damages the interface always warned before, although its force and damage are right. When a large first step is the cause, the text says to begin with a step that stays elastic. A departure from the loading path that moves the balance by less than that gives no warning.

## 한국어

- galerkin: `solve_cohesive_zone_2d`는 일 수지를 깨는 하중 단계가 지금까지 가장 큰 외부 일의 5 %도 넘게 움직일 때만 경고합니다. 이전에는 작은 첫 단계가 계면을 손상시키면 힘과 손상이 맞아도 늘 경고했습니다. 큰 첫 단계가 원인이면 탄성에 머무는 단계로 시작하라고 알려 줍니다. 그보다 작게 움직이는 하중 경로 이탈에는 경고가 없습니다.
