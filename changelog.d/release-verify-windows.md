# Fixed

## English

- The release's check of the packages on PyPI works on Windows: a step without a
  named shell ran in PowerShell, where the version was empty, so the check of
  0.0.2 stopped before it installed anything. The two install checks refuse an
  empty version, and a tool test finds such a step in every workflow. The
  Release workflow can also check a published release again by hand
  (`verify_run`), without building or uploading.

## 한국어

- 릴리스가 PyPI의 패키지를 확인하는 단계가 Windows에서도 됩니다. 셸을 적지 않은 단계가
  PowerShell에서 돌아 버전이 빈 값이 됐고, 그래서 0.0.2의 확인이 아무것도 설치하기 전에
  멈췄습니다. 두 설치 검사가 빈 버전을 거부하고, 도구 시험이 모든 워크플로에서 그런 단계를
  찾습니다. 게시한 릴리스를 손으로 다시 확인할 수도 있으며(`verify_run`), 아무것도
  빌드하거나 올리지 않습니다.
