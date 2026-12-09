package fs

import (
	"errors"
	"os"
	"path/filepath"
	"strings"
	"syscall"
	"testing"
)

// 期望值与 Python SDK 的 fs.safe_fmt 一致。
func TestSafeFmt(t *testing.T) {
	tests := []struct {
		in, want string
	}{
		{"abc<>:\"/\\|?*#%def", "abc_def"},   // 连续非法字符折叠为单个下划线
		{"a.b-c_d", "a_b_c_d"},               // . 与 - 替换
		{"...---", "unknown"},                // 全非法 → fallback
		{"实验-run.01", "实验_run_01"},           // 多字节字符保留
		{"a//b", "a_b"},                      // 斜杠清洗
		{"  spaces  ", "spaces"},             // 首尾空白剥离
		{"__x__", "x"},                       // 折叠 + 剥离
		{"a\x00b\x7fc", "a_b_c"},             // 控制字符与 DEL
		{"normal_id-0123", "normal_id_0123"}, // 常规 run_id
	}
	for _, tc := range tests {
		if got := SafeFmt(tc.in, "unknown"); got != tc.want {
			t.Fatalf("SafeFmt(%q) = %q, want %q", tc.in, got, tc.want)
		}
	}
}

func TestSafeTruncate(t *testing.T) {
	tests := []struct {
		in      string
		max     int
		want    string
		trunced bool
	}{
		{"abcdefghijklmnopqrstuvwxyz", 10, "abc...wxyz", true},
		{"abcdefghijklmnopqrstuvwxyz", 7, "abc...z", true},
		{"abcdefghijklmnopqrstuvwxyz", 8, "abc...yz", true},
		{"short", 10, "short", false},
		{strings.Repeat("a", 99), 100, strings.Repeat("a", 99), false},
		// 101 字节触发截断：3 + "..." + 94 字节
		{strings.Repeat("a", 101), 100, "aaa" + "..." + strings.Repeat("a", 94), true},
		// 多字节：头部 3 字符 9 字节，尾部按码点收缩至总长 ≤ 100
		{strings.Repeat("实验", 80), 100, "实验实" + "..." + strings.Repeat("验实", 14) + "验", true},
		// 极端多字节：é（2 字节）截断到 20
		{strings.Repeat("é", 60), 20, "ééé" + "..." + strings.Repeat("é", 5), true},
	}
	for _, tc := range tests {
		got, trunced, err := SafeTruncate(tc.in, tc.max)
		if err != nil {
			t.Fatalf("SafeTruncate(%q, %d) 报错: %v", tc.in, tc.max, err)
		}
		if got != tc.want || trunced != tc.trunced {
			t.Fatalf("SafeTruncate(%q, %d) = (%q, %v), want (%q, %v)", tc.in, tc.max, got, trunced, tc.want, tc.trunced)
		}
		if len(got) > tc.max {
			t.Fatalf("结果 %d 字节超过上限 %d", len(got), tc.max)
		}
	}

	// max < 7 且确实需要截断时报错；不需要截断时不报错。
	if _, _, err := SafeTruncate("abcdefgh", 3); err == nil {
		t.Fatal("max=3 截断应报错")
	}
	if got, _, err := SafeTruncate("abc", 3); err != nil || got != "abc" {
		t.Fatalf("短名不应报错: %q %v", got, err)
	}

	// 头部不足 3 个字符时不能 panic，仍按超限返回错误。
	if _, _, err := SafeTruncate("🚀🚀", 7); err == nil {
		t.Fatal("多字节短名截断应报错")
	}

	// maxLen - 6 超过字符数时，尾部取整个名称，不能因负下标 panic。
	// 26 个 4 字节 emoji 共 104 字节，maxLen=100 触发截断且结果不超过上限。
	got, trunced, err := SafeTruncate(strings.Repeat("🚀", 26), 100)
	if err != nil || !trunced {
		t.Fatalf("多字节长名 = (%q, %v, %v)", got, trunced, err)
	}
	if n := len(got); n > 100 {
		t.Fatalf("多字节长名截断后 %d 字节超过上限", n)
	}
}

// TestWindowsParts 覆盖 Windows 语义的路径拆分。
func TestWindowsParts(t *testing.T) {
	cases := []struct {
		in   string
		want []string
	}{
		{`sub\model.py`, []string{"sub", "model.py"}},
		{`a/b\c`, []string{"a", "b", "c"}},
		{`./a//b`, []string{"a", "b"}},
		{`..\a`, []string{"..", "a"}},
		{"", nil},
	}
	for _, tc := range cases {
		got := WindowsParts(tc.in)
		if len(got) != len(tc.want) {
			t.Fatalf("WindowsParts(%q) = %v, want %v", tc.in, got, tc.want)
		}
		for i := range got {
			if got[i] != tc.want[i] {
				t.Fatalf("WindowsParts(%q) = %v, want %v", tc.in, got, tc.want)
			}
		}
	}
}

// TestMirrorPath 覆盖镜像路径与 Sender 回退路径共用的分隔符语义。
func TestMirrorPath(t *testing.T) {
	base := filepath.Join("run", "files")
	cases := []struct {
		name string
		want string
	}{
		{`sub\model.py`, filepath.Join(base, "sub", "model.py")},
		{`a/b\c`, filepath.Join(base, "a", "b", "c")},
		{`./a//b`, filepath.Join(base, "a", "b")},
	}
	for _, tc := range cases {
		if got := MirrorPath(base, tc.name); got != tc.want {
			t.Fatalf("MirrorPath(%q) = %q, want %q", tc.name, got, tc.want)
		}
	}
}

// TestWindowsBase 覆盖 Windows 语义的文件名提取。
func TestWindowsBase(t *testing.T) {
	cases := []struct {
		in   string
		want string
	}{
		{`C:\runs\files\config.yaml`, "config.yaml"},
		{"a/b", "b"},
		{"plain", "plain"},
		{"", ""},
	}
	for _, tc := range cases {
		if got := WindowsBase(tc.in); got != tc.want {
			t.Fatalf("WindowsBase(%q) = %q, want %q", tc.in, got, tc.want)
		}
	}
}

func TestWriteAtomic(t *testing.T) {
	dir := t.TempDir()
	path := filepath.Join(dir, "state.json")

	if err := WriteAtomic(path, []byte("v1"), 0o600, false); err != nil {
		t.Fatalf("WriteAtomic v1: %v", err)
	}
	got, err := os.ReadFile(path)
	if err != nil || string(got) != "v1" {
		t.Fatalf("ReadFile v1 = (%q, %v), want v1", got, err)
	}

	if err = WriteAtomic(path, []byte("v2"), 0o644, true); err != nil {
		t.Fatalf("WriteAtomic v2: %v", err)
	}
	got, err = os.ReadFile(path)
	if err != nil || string(got) != "v2" {
		t.Fatalf("ReadFile v2 = (%q, %v), want v2", got, err)
	}

	failOps := defaultAtomicOps(false)
	failOps.write = func(fp *os.File, data []byte) error {
		_, _ = fp.Write(data[:len(data)/2])
		return errors.New("injected write failure")
	}
	if err = writeAtomic(path, []byte("v3-partial"), 0o644, true, failOps); err == nil {
		t.Fatal("writeAtomic with failing writer must return error")
	}
	after, err := os.ReadFile(path)
	if err != nil || string(after) != "v2" {
		t.Fatalf("existing file altered after failure: (%q, %v), want v2", after, err)
	}
	entries, err := os.ReadDir(dir)
	if err != nil {
		t.Fatalf("ReadDir: %v", err)
	}
	if len(entries) != 1 || entries[0].Name() != "state.json" {
		t.Fatalf("unexpected temp files left in %s: %v", dir, entries)
	}
}

func TestWriteAtomicBestEffortPermAndSyncFallback(t *testing.T) {
	dir := t.TempDir()
	path := filepath.Join(dir, "checkpoint.json")

	// bestEffortPerm=true 时，chmod 返回权限/不支持错误应降级放行（SMB/NFS root_squash/FUSE）。
	for _, chmodErr := range []error{os.ErrPermission, errors.ErrUnsupported, syscall.EINVAL} {
		ops := defaultAtomicOps(true)
		ops.chmod = func(string, os.FileMode) error { return chmodErr }
		if err := writeAtomic(path, []byte("ok-chmod"), 0o644, false, ops); err != nil {
			t.Fatalf("bestEffortPerm should ignore chmod %v, got: %v", chmodErr, err)
		}
		got, err := os.ReadFile(path)
		if err != nil || string(got) != "ok-chmod" {
			t.Fatalf("ReadFile = (%q, %v), want ok-chmod", got, err)
		}
	}

	// bestEffortPerm=true 时，非权限类硬错误（如 EIO）仍应报错，不得吞掉。
	ioOps := defaultAtomicOps(true)
	ioOps.chmod = func(string, os.FileMode) error { return syscall.EIO }
	if err := writeAtomic(path, []byte("should-fail"), 0o644, false, ioOps); err == nil {
		t.Fatal("bestEffortPerm must not ignore EIO from chmod")
	}

	// 严格模式（WriteAtomic，用于 port-file 等 0600 文件）下 chmod 失败必须报错。
	strictOps := defaultAtomicOps(false)
	strictOps.chmod = func(string, os.FileMode) error { return os.ErrPermission }
	if err := writeAtomic(path, []byte("strict-fail"), 0o600, false, strictOps); err == nil {
		t.Fatal("strict WriteAtomic must fail on chmod permission error")
	}

	// 不支持 fsync 的文件系统（EINVAL/ErrUnsupported）应放行；真实 I/O 错误（EIO）必须报错。
	for _, syncErr := range []error{errors.ErrUnsupported, syscall.EINVAL} {
		ops := defaultAtomicOps(false)
		ops.sync = func(*os.File) error { return syncErr }
		if err := writeAtomic(path, []byte("ok-sync"), 0o644, true, ops); err != nil {
			t.Fatalf("WriteAtomic should ignore unsupported sync %v, got: %v", syncErr, err)
		}
	}
	syncIOOps := defaultAtomicOps(false)
	syncIOOps.sync = func(*os.File) error { return syscall.EIO }
	if err := writeAtomic(path, []byte("sync-io-fail"), 0o644, true, syncIOOps); err == nil {
		t.Fatal("WriteAtomic must fail on sync EIO")
	}

	// 公开入口冒烟验证。
	if err := WriteAtomicBestEffortPerm(path, []byte("public-ok"), 0o644, true); err != nil {
		t.Fatalf("WriteAtomicBestEffortPerm: %v", err)
	}
	got, err := os.ReadFile(path)
	if err != nil || string(got) != "public-ok" {
		t.Fatalf("ReadFile = (%q, %v), want public-ok", got, err)
	}
}
