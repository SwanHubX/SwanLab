// Package rpcstatus 定义内部轻量 RPC 状态码、结构化错误与 HTTP 状态映射。
package rpcstatus

import (
	"context"
	"errors"
	"fmt"
	"net/http"
)

// Code 表示与协议状态一一对应的规范 RPC 状态码（数值与原 gRPC 规范数字码对齐）。
type Code uint32

// 规范 RPC 状态码枚举；仅收录 SwanLab Core IPC 实际使用的状态。
const (
	OK                 Code = 0
	Canceled           Code = 1
	InvalidArgument    Code = 3
	DeadlineExceeded   Code = 4
	NotFound           Code = 5
	ResourceExhausted  Code = 8
	FailedPrecondition Code = 9
	Unimplemented      Code = 12
	Internal           Code = 13
	Unavailable        Code = 14
	Unauthenticated    Code = 16
)

type codeInfo struct {
	name       string
	httpStatus int
}

var codeTable = map[Code]codeInfo{
	OK:                 {name: "OK", httpStatus: http.StatusOK},
	Canceled:           {name: "CANCELED", httpStatus: http.StatusRequestTimeout},
	InvalidArgument:    {name: "INVALID_ARGUMENT", httpStatus: http.StatusBadRequest},
	DeadlineExceeded:   {name: "DEADLINE_EXCEEDED", httpStatus: http.StatusGatewayTimeout},
	NotFound:           {name: "NOT_FOUND", httpStatus: http.StatusNotFound},
	ResourceExhausted:  {name: "RESOURCE_EXHAUSTED", httpStatus: http.StatusTooManyRequests},
	FailedPrecondition: {name: "FAILED_PRECONDITION", httpStatus: http.StatusPreconditionFailed},
	Unimplemented:      {name: "UNIMPLEMENTED", httpStatus: http.StatusNotImplemented},
	Internal:           {name: "INTERNAL", httpStatus: http.StatusInternalServerError},
	Unavailable:        {name: "UNAVAILABLE", httpStatus: http.StatusServiceUnavailable},
	Unauthenticated:    {name: "UNAUTHENTICATED", httpStatus: http.StatusUnauthorized},
}

// String 返回规范状态名（如 "NOT_FOUND"）。未知状态码返回 "CODE(<n>)"。
func (c Code) String() string {
	if info, ok := codeTable[c]; ok {
		return info.name
	}
	return fmt.Sprintf("CODE(%d)", uint32(c))
}

// NumericCode 返回状态码对应的规范数字码。
func (c Code) NumericCode() uint32 {
	return uint32(c)
}

// HTTPStatus 返回状态码默认映射的 HTTP 状态码；未知状态码回退为 500。
func (c Code) HTTPStatus() int {
	if info, ok := codeTable[c]; ok {
		return info.httpStatus
	}
	return http.StatusInternalServerError
}

// StatusError 携带规范 RPC 状态码、HTTP 状态码与错误描述。
type StatusError struct {
	code       Code
	httpStatus int
	message    string
}

// Error 实现 error 接口，输出包含规范状态名与描述的文本。
func (e *StatusError) Error() string {
	if e == nil {
		return "<nil>"
	}
	return fmt.Sprintf("rpc error: code = %s desc = %s", e.code.String(), e.message)
}

// Code 返回错误关联的规范 RPC 状态码。
func (e *StatusError) Code() Code {
	if e == nil {
		return OK
	}
	return e.code
}

// HTTPStatus 返回错误应使用的 HTTP 状态码；未显式覆盖时使用状态码默认映射。
func (e *StatusError) HTTPStatus() int {
	if e == nil {
		return http.StatusOK
	}
	if e.httpStatus != 0 {
		return e.httpStatus
	}
	return e.code.HTTPStatus()
}

// Message 返回不包含状态前缀的原始错误说明。
func (e *StatusError) Message() string {
	if e == nil {
		return ""
	}
	return e.message
}

// Error 创建携带指定状态码与说明的错误；当 code 为 OK 时返回 nil。
func Error(code Code, msg string) error {
	if code == OK {
		return nil
	}
	return &StatusError{code: code, message: msg}
}

// Errorf 按格式化字符串创建指定状态码的错误；当 code 为 OK 时返回 nil。
func Errorf(code Code, format string, args ...any) error {
	if code == OK {
		return nil
	}
	return &StatusError{code: code, message: fmt.Sprintf(format, args...)}
}

// ErrorWithHTTPStatus 创建指定状态码与自定义 HTTP 状态码（如 413 Payload Too Large）的错误。
func ErrorWithHTTPStatus(code Code, httpStatus int, msg string) error {
	if code == OK {
		return nil
	}
	return &StatusError{code: code, httpStatus: httpStatus, message: msg}
}

// CodeOf 提取错误对应的规范状态码；nil 返回 OK，上下文超时/取消按对应状态返回，其余归为 Internal。
func CodeOf(err error) Code {
	return FromError(err).Code()
}

// FromError 将任意 error 转换为非 nil 的 *StatusError（err 为 nil 时返回 nil）。
func FromError(err error) *StatusError {
	if err == nil {
		return nil
	}
	var se *StatusError
	if errors.As(err, &se) {
		return se
	}
	switch {
	case errors.Is(err, context.DeadlineExceeded):
		return &StatusError{code: DeadlineExceeded, message: err.Error()}
	case errors.Is(err, context.Canceled):
		return &StatusError{code: Canceled, message: err.Error()}
	default:
		return &StatusError{code: Internal, message: err.Error()}
	}
}
