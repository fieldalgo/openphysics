# Changed

## English

- Tests: **three tests with very long parameters have short ids.** pytest puts the running test's id in the environment variable `PYTEST_CURRENT_TEST`, and Windows refuses a variable over 32,767 characters, so the setup of `test_a_literal_over_the_digit_bound_is_refused_before_any_conversion` failed there for its 320,002-character literal (2 Windows Server 2022 errors); `test_invalid_request_never_runs_the_worker` and `test_a_long_material_name_is_cut_in_the_404` had ids of 131,158 and 320,210 characters. The parameters and assertions are unchanged.

## 한국어

- 테스트: **매개변수가 아주 긴 테스트 세 개에 짧은 id를 줍니다.** pytest는 실행 중인 테스트의 id를 환경 변수 `PYTEST_CURRENT_TEST`에 넣는데, Windows는 32,767자를 넘는 변수를 거부합니다. 그래서 `test_a_literal_over_the_digit_bound_is_refused_before_any_conversion`의 준비 단계가 320,002자 리터럴에서 실패했습니다(Windows Server 2022 오류 2개). `test_invalid_request_never_runs_the_worker`와 `test_a_long_material_name_is_cut_in_the_404`의 id는 131,158자와 320,210자였습니다. 매개변수와 단언은 그대로입니다.
