# Changed

## English

- `simcase.export.export_cad_time_series` names its frames `<name>_<k>.vtu` with k from 0 and no padding, so that with `name="fields"` its files are those of the ZIP `export_cad_record` writes, byte for byte.

## 한국어

- `simcase.export.export_cad_time_series`가 프레임 이름을 자리 채움 없이 0부터 `<name>_<k>.vtu`로 씁니다. 그래서 `name="fields"`이면 그 파일들이 `export_cad_record`가 쓰는 ZIP의 파일들과 바이트까지 같습니다.
