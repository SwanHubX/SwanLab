from typing import Optional

from swanlab import vendor
from swanlab.converter.base import BaseConverter


class MLFlowConverter(BaseConverter):
    """Convert a single MLflow experiment to a SwanLab project.

    MLflow experiment → SwanLab project, MLflow run → SwanLab run.

    Example::

        mlf = MLFlowConverter(project="my-swanlab-proj")
        mlf.run(tracking_uri="http://localhost:5000", experiment="my-experiment")
        mlf.run(tracking_uri="http://localhost:5000", experiment="my-experiment", run_id="abc123")
    """

    def run(  # type: ignore[override]
        self,
        tracking_uri: str,
        experiment: str,
        run_id: Optional[str] = None,
    ) -> None:
        mlflow = vendor.mlflow

        import swanlab

        client = mlflow.MlflowClient(tracking_uri=tracking_uri)

        try:
            ex = client.get_experiment(experiment)
        except mlflow.exceptions.MlflowException:
            ex = client.get_experiment_by_name(experiment)
        if not ex:
            raise ValueError(f'Could not find MLflow experiment with id or name "{experiment}"')

        if run_id is not None:
            try:
                run = client.get_run(run_id)
            except mlflow.exceptions.MlflowException as e:
                if getattr(e, "error_code", None) not in (
                    "RESOURCE_DOES_NOT_EXIST",
                    "INVALID_PARAMETER_VALUE",
                    "INVALID_STATE",
                ):
                    raise
                raise ValueError(
                    f'Could not find MLflow run with id "{run_id}" in experiment "{ex.name}"'
                ) from e
            if run.info.experiment_id != ex.experiment_id or run.info.lifecycle_stage != "active":
                raise ValueError(f'Could not find MLflow run with id "{run_id}" in experiment "{ex.name}"')
            runs = [run]
        else:
            # search_runs returns one page at a time; follow the token to the last page.
            runs = []
            page_token = None
            while True:
                page = client.search_runs(ex.experiment_id, page_token=page_token)
                runs.extend(page)
                page_token = page.token
                if not page_token:
                    break

        print(f'Experiment "{ex.name}" - {len(runs)} run(s) to convert.')

        for run in runs:
            mlflow_run_id = run.info.run_id
            mlflow_run_name = run.data.tags.get("mlflow.runName")
            description = run.data.tags.get("mlflow.note.content")
            swanlab.login(relogin=True)
            swanlab_run = swanlab.init(
                project=self.project or ex.name,
                workspace=self.workspace,
                mode=self.mode,  # type: ignore[arg-type]
                log_dir=self.log_dir,
                name=mlflow_run_name,
                description=description,
                reinit=True,
            )

            swanlab_run.config.update(
                {
                    "mlflow_run_id": mlflow_run_id,
                    "mlflow_run_name": mlflow_run_name,
                    "mlflow_run_description": description,
                    "mlflow_run_params": run.data.params,
                    "mlflow_run_tags": {k: v for k, v in run.data.tags.items() if not k.startswith("mlflow.")},
                }
            )

            all_metric_histories = {}
            for key in run.data.metrics.keys():
                all_metric_histories[key] = client.get_metric_history(mlflow_run_id, key)

            total_metrics = sum(len(h) for h in all_metric_histories.values())
            print(f"  Converting run: {mlflow_run_name or mlflow_run_id[:8]} ({total_metrics} metrics)")

            for key, history in all_metric_histories.items():
                for m in history:
                    swanlab_run.log({m.key: m.value}, step=m.step)

            swanlab_run.finish()
            print(f"  Finished converting run: {mlflow_run_name or mlflow_run_id[:8]}")

        print("All MLflow runs converted successfully.")
