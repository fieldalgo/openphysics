# Changed

## English

- **A release uploads eight of the nine distributions to PyPI: `meshloom` stays out for now.** It keeps the shared version and is built and checked with the others, but the `Release` workflow drops its files (`tools/check_distributions.py --select-release`); PyPI holds only its empty `0.0.1` reservation. `simcase`'s refusals of 3D meshes and drawings without meshloom now say to build it from source instead of `pip install meshloom`, which would install that empty reservation. [Publishing](docs/development.md#publishing).

## 한국어

- **릴리스는 배포판 아홉 개 가운데 여덟 개를 PyPI에 올립니다. `meshloom`은 아직 빠집니다.** 버전은 계속 함께 쓰고 함께 빌드하고 검사하지만, `Release` 워크플로가 그 파일을 뺍니다(`tools/check_distributions.py --select-release`). PyPI에는 빈 `0.0.1` 예약만 있습니다. meshloom이 없을 때 `simcase`가 3D 메시와 그리기를 거부하는 문구는 이제 그 빈 예약을 설치하게 되는 `pip install meshloom` 대신 소스에서 빌드하라고 안내합니다. [배포](development.md#배포pypi).
