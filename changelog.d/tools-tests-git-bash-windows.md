# Changed

## English

- Tests: **the workflow gate tests run the gate scripts with Git's bash on Windows.** They ran a bare `bash`, which Windows resolves to the WSL launcher in System32; on a runner without a WSL distribution it prints that none is installed and exits 1, so 4 gate tests failed on Windows Server 2022. They now take the first `bash` on `PATH` outside System32, which is the bash of a GitHub `shell: bash` step.

## 한국어

- 테스트: **워크플로 게이트 테스트가 Windows에서 Git의 bash로 게이트 스크립트를 돌립니다.** 그냥 `bash`를 실행했는데, Windows는 이를 System32의 WSL 실행기로 찾습니다. WSL 배포판이 없는 러너에서는 설치된 배포판이 없다고 쓰고 1로 끝나, Windows Server 2022에서 게이트 테스트 4개가 실패했습니다. 이제 `PATH`에서 System32 밖의 첫 `bash`를 쓰며, 이것이 GitHub `shell: bash` 단계의 bash입니다.
