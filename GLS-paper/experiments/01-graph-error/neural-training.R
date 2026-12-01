# Study 1 entry points retain their original calling conventions and artifacts.
study1_neural_samples <- getFromNamespace(".rolling_neural_samples", "bdynets")
study1_neural_forecast <- bdynets::gls_neural_forecast
