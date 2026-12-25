# Added

## English

- CAD worker tests: **the cone apex repair now has a hand-made case that fails as NIST STC-07 does**. A cone is cut 6e-6 mm short of its apex, in a body whose tolerance is 1e-3 mm. The kernel's check then fails only SMLib's pole test (`SmSurface #5`, owner `SmCone`), because that test calls a side "close to singular" when it lies within half the face's tolerance. The `apex` fix moves the one row onto the apex, by 1.47e-5 mm, and the body passes the whole check. The same cut at the cone's own tolerance of 2e-5 mm passes as it is, and is never touched. Before this, the apex path had no case in the repository, because STC-07 is kept outside it.

## 한국어

- CAD 작업기 시험: **원뿔 apex 수리에 NIST STC-07과 같이 실패하는 손 사례가 생겼습니다**. 몸체 공차 1e-3 mm에서 원뿔을 apex 6e-6 mm 앞에서 자릅니다. 그러면 커널 검사는 SMLib 극 시험(`SmSurface #5`, owner `SmCone`)으로만 실패합니다. 이 시험은 변이 면 공차의 절반 안에 있으면 «거의 특이»로 보기 때문입니다. `apex` 고침은 그 한 줄을 1.47e-5 mm 옮겨 apex에 맞추고, 몸체는 검사 전체를 통과합니다. 원뿔 자체의 공차 2e-5 mm에서는 같은 자름이 그대로 통과하고 손대지 않습니다. 지금까지 apex 경로는 저장소 안에 사례가 없었습니다. STC-07은 저장소 밖에 두기 때문입니다.
