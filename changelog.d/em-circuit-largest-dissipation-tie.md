# Fixed

## English

- `simcase`: **the largest numerical dissipation of a circuit no longer takes its sign and time from the last digit.** BDF2 gives a step's loss back at the next step, and the summary named whichever of the two equal sizes rounded larger: a capacitor charged by a stepped source was reported losing +2.45e-5 J on Linux and -2.45e-5 J on macOS. Of steps equal to rounding the first is now given. [Transient eddy-current documents](docs/packages/simcase/em_transient_eddy2d.md).

## 한국어

- `simcase`: **회로의 가장 큰 수치 소산이 더 이상 마지막 자리로 부호와 시각을 정하지 않습니다.** BDF2는 한 단계의 손실을 다음 단계에 되돌려 주는데, 요약은 같은 두 크기 가운데 반올림이 더 큰 쪽을 적어서, 계단 전원으로 충전되는 커패시터가 Linux에서는 +2.45e-5 J, macOS에서는 -2.45e-5 J를 잃는다고 나왔습니다. 이제 반올림 안에서 같은 단계들 가운데 첫 단계를 줍니다. [과도 와전류 문서](packages/simcase/em_transient_eddy2d.md).
