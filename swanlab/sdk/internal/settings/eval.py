"""Evaluation-only settings. They do not affect the training transport."""

from typing import Optional

from pydantic import BaseModel, ConfigDict, Field, field_validator


class EvalSettings(BaseModel):
    max_samples: Optional[int] = Field(default=1000, ge=0, strict=True)
    """Maximum detailed samples per evaluation. Zero sends only aggregates. None removes the cap."""

    @field_validator("max_samples", mode="before")
    @classmethod
    def parse_limit(cls, value):
        # Nested environment variables arrive as strings.
        return int(value) if isinstance(value, str) and value.isdecimal() else value

    model_config = ConfigDict(frozen=True)
