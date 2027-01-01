package sender

import (
	"bytes"
	"context"
	"crypto/md5"
	"errors"
	"fmt"
	"io/fs"
	"math/rand"
	"net/http"
	"os"
	"path/filepath"
	"testing"

	"golang.org/x/sync/semaphore"
	"google.golang.org/protobuf/encoding/protojson"
	"google.golang.org/protobuf/types/known/timestamppb"

	"github.com/swanhubx/swanlab/core/internal/client"
	"github.com/swanhubx/swanlab/core/internal/uploader"
	recordv1 "github.com/swanhubx/swanlab/core/proto/swanlab/record/v1"
)

// TestFileMD5 覆盖已知向量与空文件。
func TestFileMD5(t *testing.T) {
	cases := []struct {
		name    string
		content []byte
		want    string
	}{
		{"abc", []byte("abc"), "900150983cd24fb0d6963f7d28e17f72"},
		{"empty", nil, "d41d8cd98f00b204e9800998ecf8427e"},
	}
	for _, tc := range cases {
		t.Run(tc.name, func(t *testing.T) {
			path := writeSaveFile(t, t.TempDir(), "file.bin", tc.content)
			got, err := fileMD5(path)
			if err != nil {
				t.Fatalf("fileMD5: %v", err)
			}
			if got != tc.want {
				t.Fatalf("md5 = %q, want %q", got, tc.want)
			}
		})
	}
	if _, err := fileMD5(filepath.Join(t.TempDir(), "missing")); err == nil {
		t.Fatal("fileMD5 on a missing file should fail")
	}

	// 大文件跨多个读取块：确保整个文件参与哈希而不只是首块。
	large := bytes.Repeat([]byte("swanlab"), 1<<14)
	largePath := writeSaveFile(t, t.TempDir(), "large.bin", large)
	want := fmt.Sprintf("%x", md5.Sum(large))
	if got, err := fileMD5(largePath); err != nil || got != want {
		t.Fatalf("fileMD5(large) = %q, %v; want %q", got, err, want)
	}
}

// TestEncodeTimestamp 覆盖合法边界、越界值与非法纳秒。
func TestEncodeTimestamp(t *testing.T) {
	cases := []struct {
		name string
		ts   *timestamppb.Timestamp
		want string
		ok   bool
	}{
		{"nil", nil, "", false},
		{"epoch", &timestamppb.Timestamp{}, "1970-01-01T00:00:00Z", true},
		{"1ns", &timestamppb.Timestamp{Nanos: 1}, "1970-01-01T00:00:00.000000001Z", true},
		{"100ns", &timestamppb.Timestamp{Nanos: 100}, "1970-01-01T00:00:00.000000100Z", true},
		{"1us", &timestamppb.Timestamp{Nanos: 1_000}, "1970-01-01T00:00:00.000001Z", true},
		{"1ms", &timestamppb.Timestamp{Nanos: 1_000_000}, "1970-01-01T00:00:00.001Z", true},
		{"trailing zero ms", &timestamppb.Timestamp{Nanos: 120_000_000}, "1970-01-01T00:00:00.120Z", true},
		{"max nanos", &timestamppb.Timestamp{Nanos: 999_999_999}, "1970-01-01T00:00:00.999999999Z", true},
		{"before epoch", &timestamppb.Timestamp{Seconds: -1, Nanos: 500_000_000}, "1969-12-31T23:59:59.500Z", true},
		{"min", &timestamppb.Timestamp{Seconds: minTimestampSeconds}, "0001-01-01T00:00:00Z", true},
		{"below min", &timestamppb.Timestamp{Seconds: minTimestampSeconds - 1}, "", false},
		{"max", &timestamppb.Timestamp{Seconds: maxTimestampSeconds, Nanos: 999_999_999}, "9999-12-31T23:59:59.999999999Z", true},
		{"above max", &timestamppb.Timestamp{Seconds: maxTimestampSeconds + 1}, "", false},
		{"nanos at second", &timestamppb.Timestamp{Nanos: nanoPerSecond}, "", false},
		{"negative nanos", &timestamppb.Timestamp{Nanos: -1}, "", false},
	}
	for _, tc := range cases {
		t.Run(tc.name, func(t *testing.T) {
			got, ok := encodeTimestamp(tc.ts)
			if ok != tc.ok || got != tc.want {
				t.Fatalf("encodeTimestamp(%v) = %q, %v; want %q, %v", tc.ts, got, ok, tc.want, tc.ok)
			}
		})
	}
}

// TestEncodeTimestampMatchesProtojson 以 protojson 为真值做差分，防止排版规则漂移。
func TestEncodeTimestampMatchesProtojson(t *testing.T) {
	rng := rand.New(rand.NewSource(1))
	for i := 0; i < 20000; i++ {
		ts := &timestamppb.Timestamp{
			Seconds: rng.Int63n(maxTimestampSeconds-minTimestampSeconds+1) + minTimestampSeconds,
			Nanos:   rng.Int31n(nanoPerSecond),
		}
		raw, err := protojson.Marshal(ts)
		if err != nil {
			t.Fatalf("protojson.Marshal(%v): %v", ts, err)
		}
		want := string(raw[1 : len(raw)-1])
		if got, ok := encodeTimestamp(ts); !ok || got != want {
			t.Fatalf("encodeTimestamp(%v) = %q, %v; want %q", ts, got, ok, want)
		}
	}
}

// BenchmarkEncodeTimestamp 钉住时间戳格式化基准，改动需同机同 Go 版本对照。
func BenchmarkEncodeTimestamp(b *testing.B) {
	ts := &timestamppb.Timestamp{Seconds: 1_700_000_000, Nanos: 123_456_000}
	b.ReportAllocs()
	for i := 0; i < b.N; i++ {
		if _, ok := encodeTimestamp(ts); !ok {
			b.Fatal("encodeTimestamp failed")
		}
	}
}

// BenchmarkFileMD5 覆盖小文件与大文件两种读取规模。
func BenchmarkFileMD5(b *testing.B) {
	dir := b.TempDir()
	for _, size := range []int{4 << 10, 1 << 20} {
		path := filepath.Join(dir, fmt.Sprintf("%d.bin", size))
		if err := os.WriteFile(path, bytes.Repeat([]byte("s"), size), 0o600); err != nil {
			b.Fatal(err)
		}
		b.Run(fmt.Sprintf("%dKiB", size>>10), func(b *testing.B) {
			b.ReportAllocs()
			for i := 0; i < b.N; i++ {
				if _, err := fileMD5(path); err != nil {
					b.Fatal(err)
				}
			}
		})
	}
}

// TestPutErrorRetryable 覆盖对象存储 PUT 失败的分类。
func TestPutErrorRetryable(t *testing.T) {
	cases := []struct {
		name string
		err  error
		want bool
	}{
		{"forbidden", &client.APIError{Method: http.MethodPut, StatusCode: http.StatusForbidden}, true},
		{"server error", &client.APIError{Method: http.MethodPut, StatusCode: http.StatusInternalServerError}, true},
		{"transport", &client.APIError{Method: http.MethodPut, Code: "network_error", Retryable: true}, true},
		{"protocol", client.NewProtocolError(http.MethodPut, "https://s3", "bad_response", "bad", nil), false},
		{"local", &fs.PathError{Op: "open", Path: "a.txt", Err: fs.ErrNotExist}, false},
		{"canceled", context.Canceled, true},
		{"deadline", context.DeadlineExceeded, true},
	}
	for _, tc := range cases {
		t.Run(tc.name, func(t *testing.T) {
			if got := putErrorRetryable(tc.err); got != tc.want {
				t.Fatalf("putErrorRetryable(%v) = %v, want %v", tc.err, got, tc.want)
			}
		})
	}
}

// TestComputeMD5s 覆盖批量 MD5 的顺序与错误槽位。
func TestComputeMD5s(t *testing.T) {
	dir := t.TempDir()
	paths := []string{
		writeSaveFile(t, dir, "a.txt", []byte("abc")),
		filepath.Join(dir, "missing"),
	}
	digests, errs := computeMD5s(context.Background(), paths)
	if digests[0] != "900150983cd24fb0d6963f7d28e17f72" {
		t.Fatalf("digest = %q", digests[0])
	}
	if errs[0] != nil {
		t.Fatalf("errs[0] = %v", errs[0])
	}
	if errs[1] == nil {
		t.Fatal("missing file should produce an error")
	}
}

// TestMergeResult 覆盖三态结果的合并。
func TestMergeResult(t *testing.T) {
	first := recordv1.Record{Num: 1}
	second := recordv1.Record{Num: 2}
	merged := mergeResult(
		uploader.Result{Confirmed: []*recordv1.Record{&first}, Failures: []uploader.Failure{{Message: "a"}}},
		uploader.Result{Remaining: []*recordv1.Record{&second}, Failures: []uploader.Failure{{Message: "b"}}},
	)
	if len(merged.Confirmed) != 1 || merged.Confirmed[0] != &first {
		t.Fatalf("confirmed = %v", merged.Confirmed)
	}
	if len(merged.Remaining) != 1 || merged.Remaining[0] != &second {
		t.Fatalf("remaining = %v", merged.Remaining)
	}
	if len(merged.Failures) != 2 {
		t.Fatalf("failures = %d, want 2", len(merged.Failures))
	}
}

// TestRunConcurrently 覆盖错误按索引落位与 ctx 取消。
func TestRunConcurrently(t *testing.T) {
	errs := runConcurrently(context.Background(), semaphore.NewWeighted(2), 4, func(i int) error {
		if i%2 == 1 {
			return errors.New("odd")
		}
		return nil
	})
	for i, err := range errs {
		if (i%2 == 1) != (err != nil) {
			t.Fatalf("errs[%d] = %v", i, err)
		}
	}

	ctx, cancel := context.WithCancel(context.Background())
	cancel()
	canceled := runConcurrently(ctx, semaphore.NewWeighted(2), 3, func(int) error { return nil })
	for i, err := range canceled {
		if !errors.Is(err, context.Canceled) {
			t.Fatalf("errs[%d] = %v, want context.Canceled", i, err)
		}
	}
}
