# Changed

## English

- Documentation: **the troubleshooting guide and meshine's limits say that the same model can mesh slightly differently on another platform.** simcase's workspace Joule heating strip gives 289 nodes on macOS arm64 and 288 on Linux, Windows and macOS x86-64, because scipy's macOS arm64 Qhull breaks an exact cocircular tie the other way; the values agree within the discretization error, and a run repeats exactly on the same computer with the same packages. No code or mesh changes. [Troubleshooting](docs/guide/troubleshooting.md), [meshine limits](docs/packages/meshine/overview.md#limits).

## 한국어

- 문서: **문제 해결 안내와 meshine 한계에 같은 모델이 다른 플랫폼에서 조금 다르게 메시될 수 있다고 적었습니다.** simcase 작업 공간의 Joule 가열 띠는 macOS arm64에서 절점 289개, Linux·Windows·macOS x86-64에서 288개입니다. scipy macOS arm64 빌드의 Qhull이 정확히 같은 원 위의 동률을 반대로 풀기 때문입니다. 값은 이산화 오차 안에서 같고, 같은 컴퓨터에서 같은 패키지로 돌리면 정확히 반복됩니다. 코드와 메시는 바뀌지 않습니다. [문제 해결](guide/troubleshooting.md), [meshine 한계](packages/meshine/overview.md#한계).
