"""Evaluation-only settings. They do not affect the training transport."""

from typing import Optional

from pydantic import BaseModel, ConfigDict, field_validator


class EvalSettings(BaseModel):
    max_samples: Optional[int] = 1000
    """Maximum detailed samples per evaluation. Zero sends only aggregates. None removes the cap."""

    @field_validator("max_samples", mode="before")
    @classmethod
    def parse_limit(cls, value):
        # Settings is also built for training. Defer invalid values to the safe
        # evaluation boundary, without retaining arbitrary input in config dumps.
        if value is None or type(value) is int:
            return value
        if isinstance(value, str) and value.isdecimal():
            try:
                return int(value)
            except ValueError:
                pass
        return -1

    model_config = ConfigDict(frozen=True)
