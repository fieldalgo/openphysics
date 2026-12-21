# Changed

## English

- Development guide: **the full suite by hand on Python 3.13 and 3.14.** The guide records a run of the whole source suite, slow studies included, as the 18 CI parts on CPython 3.13.18 and 3.14.6 with 3.12.13 as the control. No test failed for a reason tied to the Python version. Eight memory-heavy tests did not complete inside a 15 GB machine. Seven of them pass alone on all three versions, with their peak memory listed; one slow study is killed alone on every version. The classifiers stay at 3.12, and the guide lists the first releases with 3.13 and 3.14 wheels. [Development guide](docs/development.md#newer-python-versions-report-only).

## 한국어

- 개발 안내: **Python 3.13과 3.14에서 손으로 돌린 전체 시험.** slow 연구를 포함한 소스 시험 전체를 CI의 18개 부분으로 CPython 3.13.18과 3.14.6에서 돌리고 3.12.13을 대조군으로 쓴 결과를 적었습니다. Python 버전 때문에 실패한 시험은 없었습니다. 메모리를 많이 쓰는 시험 여덟 개는 15 GB 기계 안에서 끝나지 않았습니다. 그 가운데 일곱 개는 세 버전 모두에서 따로 돌리면 통과하며 최대 메모리를 함께 적었고, slow 연구 하나는 어느 버전에서도 따로 돌려도 강제 종료됩니다. 분류자는 3.12에 그대로 두고, 3.13과 3.14 휠이 있는 첫 릴리스를 적었습니다. [개발 안내](development.md#새-python-버전보고-전용).
