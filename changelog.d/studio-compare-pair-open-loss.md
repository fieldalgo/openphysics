# Fixed

## English

- Studio: Compare's loss cell for a degenerate pair of an open-boundary run agrees with what Results shows for each member. It averaged the members' raw dB/cm without their candidates' attenuation status, so a pair whose members Results shows as "not resolved", or as "< 0.01 dB/cm" for a numerically unresolved attenuation, read as "mean < 0.01 dB/cm" or "mean 0.05000 dB/cm". A pair with a member not resolved now shows that member's "not resolved" text, a pair with every member below the floor shows "< 0.01 dB/cm", neither with a mean, and a member below the floor counts as 0 in a mean. [Workspace](docs/packages/simcase/workspace.md).

## 한국어

- Studio: 열린 경계 실행의 축퇴 쌍에 대한 Compare 손실 칸이 Results가 각 구성 모드에 보이는 내용과 일치합니다. 이전에는 후보의 감쇠 상태 없이 구성 모드의 dB/cm 값을 그대로 평균했으므로, Results가 "not resolved"로 보이거나 수치적으로 분해되지 않은 감쇠를 "< 0.01 dB/cm"로 보이는 쌍이 "mean < 0.01 dB/cm"나 "mean 0.05000 dB/cm"로 나왔습니다. 이제 분해되지 않은 구성 모드가 있는 쌍은 그 모드의 "not resolved" 문구를, 모든 구성 모드가 하한 아래인 쌍은 "< 0.01 dB/cm"를 평균 없이 보이고, 하한 아래인 구성 모드는 평균에서 0으로 셉니다. [작업 공간](packages/simcase/workspace.md).
