# Fixed

## English

- simcase: **A contact run whose memory count stops at its share of the limit is no longer refused when it fits.** The count is taken again with all the memory the run has left; only a count that outgrows that, or a compact bound over the limit where the count fails otherwise, refuses with `contact_memory`, so that a refusal's `need_mb` is always over its `limit_mb`. See [the CAD document v17 page](docs/packages/simcase/cad_document_v17.md).

## 한국어

- simcase: **메모리 셈이 한도의 몫에서 멈춘 접촉 실행을, 들어맞으면 더는 거절하지 않습니다.** 실행에 남은 메모리 전체로 다시 세며, 그것마저 넘는 셈이나, 셈이 다른 까닭으로 실패했을 때 한도를 넘는 압축 경계만 `contact_memory`로 거절하므로, 거절의 `need_mb`는 언제나 그 `limit_mb`보다 큽니다. [CAD 문서 v17 쪽](packages/simcase/cad_document_v17.md)을 보십시오.
