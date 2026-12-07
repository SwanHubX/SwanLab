package rpcstatus

import (
	"context"
	"errors"
	"fmt"
	"net/http"
	"strings"
	"testing"
)

func TestCodeMappingsMatchSpec(t *testing.T) {
	cases := []struct {
		code       Code
		name       string
		numeric    uint32
		httpStatus int
	}{
		{OK, "OK", 0, http.StatusOK},
		{Canceled, "CANCELED", 1, http.StatusRequestTimeout},
		{InvalidArgument, "INVALID_ARGUMENT", 3, http.StatusBadRequest},
		{DeadlineExceeded, "DEADLINE_EXCEEDED", 4, http.StatusGatewayTimeout},
		{NotFound, "NOT_FOUND", 5, http.StatusNotFound},
		{ResourceExhausted, "RESOURCE_EXHAUSTED", 8, http.StatusTooManyRequests},
		{FailedPrecondition, "FAILED_PRECONDITION", 9, http.StatusPreconditionFailed},
		{Unimplemented, "UNIMPLEMENTED", 12, http.StatusNotImplemented},
		{Internal, "INTERNAL", 13, http.StatusInternalServerError},
		{Unavailable, "UNAVAILABLE", 14, http.StatusServiceUnavailable},
		{Unauthenticated, "UNAUTHENTICATED", 16, http.StatusUnauthorized},
	}

	for _, tc := range cases {
		if got := tc.code.String(); got != tc.name {
			t.Fatalf("Code(%d).String() = %q, want %q", tc.numeric, got, tc.name)
		}
		if got := tc.code.NumericCode(); got != tc.numeric {
			t.Fatalf("Code(%s).NumericCode() = %d, want %d", tc.name, got, tc.numeric)
		}
		if got := tc.code.HTTPStatus(); got != tc.httpStatus {
			t.Fatalf("Code(%s).HTTPStatus() = %d, want %d", tc.name, got, tc.httpStatus)
		}
	}

	unknown := Code(99)
	if got := unknown.String(); got != "CODE(99)" {
		t.Fatalf("unknown Code.String() = %q, want %q", got, "CODE(99)")
	}
	if got := unknown.HTTPStatus(); got != http.StatusInternalServerError {
		t.Fatalf("unknown Code.HTTPStatus() = %d, want 500", got)
	}
}

func TestErrorConstructorsAndAccessors(t *testing.T) {
	if err := Error(OK, "ignored"); err != nil {
		t.Fatalf("Error(OK) = %v, want nil", err)
	}
	if err := Errorf(OK, "ignored %d", 1); err != nil {
		t.Fatalf("Errorf(OK) = %v, want nil", err)
	}
	if err := ErrorWithHTTPStatus(OK, http.StatusBadRequest, "ignored"); err != nil {
		t.Fatalf("ErrorWithHTTPStatus(OK) = %v, want nil", err)
	}

	err := Errorf(FailedPrecondition, "handle %s not drained", "h-1")
	se := FromError(err)
	if se.Code() != FailedPrecondition {
		t.Fatalf("Code() = %v, want FailedPrecondition", se.Code())
	}
	if se.HTTPStatus() != http.StatusPreconditionFailed {
		t.Fatalf("HTTPStatus() = %d, want 412", se.HTTPStatus())
	}
	if se.Message() != "handle h-1 not drained" {
		t.Fatalf("Message() = %q, want %q", se.Message(), "handle h-1 not drained")
	}
	if !strings.Contains(se.Error(), "FAILED_PRECONDITION") || !strings.Contains(se.Error(), "handle h-1 not drained") {
		t.Fatalf("Error() = %q, missing expected tokens", se.Error())
	}

	tooLarge := ErrorWithHTTPStatus(ResourceExhausted, http.StatusRequestEntityTooLarge, "payload too large")
	seLarge := FromError(tooLarge)
	if seLarge.Code() != ResourceExhausted {
		t.Fatalf("tooLarge.Code() = %v, want ResourceExhausted", seLarge.Code())
	}
	if seLarge.HTTPStatus() != http.StatusRequestEntityTooLarge {
		t.Fatalf("tooLarge.HTTPStatus() = %d, want 413", seLarge.HTTPStatus())
	}

	var nilErr *StatusError
	if nilErr.Code() != OK || nilErr.HTTPStatus() != http.StatusOK || nilErr.Message() != "" || nilErr.Error() != "<nil>" {
		t.Fatalf("unexpected nil *StatusError accessor result: code=%v http=%d msg=%q err=%q",
			nilErr.Code(), nilErr.HTTPStatus(), nilErr.Message(), nilErr.Error())
	}
}

func TestCodeOfAndFromError(t *testing.T) {
	if CodeOf(nil) != OK || FromError(nil) != nil {
		t.Fatal("nil error must map to OK / nil")
	}

	wrapped := fmt.Errorf("outer: %w", Error(NotFound, "missing session"))
	if got := CodeOf(wrapped); got != NotFound {
		t.Fatalf("CodeOf(wrapped NotFound) = %v, want NotFound", got)
	}

	if got := CodeOf(fmt.Errorf("wrap: %w", context.DeadlineExceeded)); got != DeadlineExceeded {
		t.Fatalf("CodeOf(DeadlineExceeded) = %v, want DeadlineExceeded", got)
	}
	if got := CodeOf(fmt.Errorf("wrap: %w", context.Canceled)); got != Canceled {
		t.Fatalf("CodeOf(Canceled) = %v, want Canceled", got)
	}
	if got := CodeOf(errors.New("boom")); got != Internal {
		t.Fatalf("CodeOf(plain error) = %v, want Internal", got)
	}
}
