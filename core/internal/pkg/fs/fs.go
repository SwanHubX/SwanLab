// Package fs 提供文件名安全化、路径拆分、镜像路径拼接与原子写文件工具。
package fs

import (
	"errors"
	"fmt"
	"os"
	"path/filepath"
	"strings"
	"syscall"
)

const (
	truncHead     = 3
	truncEllipsis = "..."
	// minTruncateLen 是 SafeTruncate 允许的最小 maxLen。
	minTruncateLen = truncHead + len(truncEllipsis) + 1
)

// osUnsafe 判断文件名中不允许的字符：<>:"/\|?*#% 以及 C0 控制字符与 DEL。
func osUnsafe(r rune) bool {
	switch r {
	case '<', '>', ':', '"', '/', '\\', '|', '?', '*', '#', '%':
		return true
	}
	return r <= 0x1f || r == 0x7f
}

// SafeFmt 将名称中的不安全字符、"." 与 "-" 替换为 "_"，折叠连续下划线，
// 并去除首尾空白与下划线；结果为空时返回 fallback。
func SafeFmt(name, fallback string) string {
	var b strings.Builder
	b.Grow(len(name))
	for _, r := range name {
		if osUnsafe(r) {
			b.WriteByte('_')
			continue
		}
		switch r {
		case '.', '-':
			b.WriteByte('_')
		default:
			b.WriteRune(r)
		}
	}
	out := b.String()
	for strings.Contains(out, "__") {
		out = strings.ReplaceAll(out, "__", "_")
	}
	out = strings.Trim(strings.TrimSpace(out), "_")
	if out == "" {
		return fallback
	}
	return out
}

// SafeTruncate 在 UTF-8 字节长度超过 maxLen 时，保留前 3 个字符与尾部字符，
// 中间以 "..." 连接，确保结果不超过 maxLen 字节；未超限时原样返回。
// 第二个返回值表示是否发生了截断。
func SafeTruncate(name string, maxLen int) (string, bool, error) {
	if len(name) <= maxLen {
		return name, false, nil
	}
	if maxLen < minTruncateLen {
		return "", false, fmt.Errorf(
			"max_length (%d) is too small for SafeTruncate, must be >= %d", maxLen, minTruncateLen)
	}

	runes := []rune(name)
	head := runes
	if len(head) > truncHead {
		head = head[:truncHead]
	}
	// 按码点切片，长度按 UTF-8 字节数校验。
	tailLen := maxLen - truncHead - len(truncEllipsis)
	// 尾部长度超过字符数时取整个名称，等价于 Python 的 name[-tail_len:]。
	if tailLen > len(runes) {
		tailLen = len(runes)
	}
	trunc := string(head) + truncEllipsis + string(runes[len(runes)-tailLen:])
	for len(trunc) > maxLen && tailLen > 1 {
		tailLen--
		trunc = string(head) + truncEllipsis + string(runes[len(runes)-tailLen:])
	}
	if len(trunc) > maxLen {
		return "", false, fmt.Errorf(
			"max_length (%d) is too small for SafeTruncate: the first %d characters already exceed %d bytes",
			maxLen, truncHead, maxLen-truncHead)
	}
	return trunc, true, nil
}

// WindowsParts 按 "/" 与 "\" 拆分相对路径，丢弃空段与 "."，保留 ".."。
func WindowsParts(name string) []string {
	parts := strings.FieldsFunc(name, func(r rune) bool { return r == '/' || r == '\\' })
	kept := parts[:0]
	for _, part := range parts {
		if part == "." {
			continue
		}
		kept = append(kept, part)
	}
	return kept
}

// WindowsBase 返回按 "/" 与 "\" 分隔后的最后一段。
func WindowsBase(path string) string {
	if index := strings.LastIndexAny(path, `/\`); index >= 0 {
		return path[index+1:]
	}
	return path
}

// MirrorPath 按 SaveRecord.name 的 Windows 分隔符语义拼接镜像路径，供 watcher 与 sender 共用。
func MirrorPath(base, name string) string {
	return filepath.Join(append([]string{base}, WindowsParts(name)...)...)
}

type atomicOps struct {
	write          func(*os.File, []byte) error
	sync           func(*os.File) error
	chmod          func(string, os.FileMode) error
	bestEffortPerm bool
}

func defaultAtomicOps(bestEffortPerm bool) atomicOps {
	return atomicOps{
		write:          writeFileData,
		sync:           (*os.File).Sync,
		chmod:          os.Chmod,
		bestEffortPerm: bestEffortPerm,
	}
}

func isIgnorableChmodErr(err error) bool {
	return errors.Is(err, os.ErrPermission) || errors.Is(err, errors.ErrUnsupported) || errors.Is(err, syscall.EINVAL)
}

func isUnsupportedSyncErr(err error) bool {
	return errors.Is(err, errors.ErrUnsupported) || errors.Is(err, syscall.EINVAL)
}

// WriteAtomic 将 data 原子写入 path：创建同目录临时文件 → 写入 → 可选 fsync → chmod → rename → 可选 syncDir。
// 任一步失败均不会破坏已有目标文件，且会清理临时文件；不支持 fsync 的文件系统（EINVAL/ErrUnsupported）自动降级。
func WriteAtomic(path string, data []byte, perm os.FileMode, durable bool) error {
	return writeAtomic(path, data, perm, durable, defaultAtomicOps(false))
}

// WriteAtomicBestEffortPerm 与 WriteAtomic 相同，但在不支持 chmod 的文件系统
// （如 SMB/CIFS、NFS root_squash、对象存储 FUSE）上忽略权限设置错误，保留挂载默认权限。
// 适用于非安全敏感数据文件（如 checkpoint.json）；port-file 等 0600 敏感文件应继续使用 WriteAtomic。
func WriteAtomicBestEffortPerm(path string, data []byte, perm os.FileMode, durable bool) error {
	return writeAtomic(path, data, perm, durable, defaultAtomicOps(true))
}

func writeAtomic(
	path string,
	data []byte,
	perm os.FileMode,
	durable bool,
	ops atomicOps,
) error {
	dir := filepath.Dir(path)
	tmp, err := os.CreateTemp(dir, "."+filepath.Base(path)+".tmp.*")
	if err != nil {
		return fmt.Errorf("create temp file in %s: %w", dir, err)
	}
	tmpName := tmp.Name()
	renamed := false
	defer func() {
		if !renamed {
			_ = os.Remove(tmpName)
		}
	}()

	if err = ops.write(tmp, data); err != nil {
		_ = tmp.Close()
		return err
	}
	if durable {
		if err = ops.sync(tmp); err != nil && !isUnsupportedSyncErr(err) {
			_ = tmp.Close()
			return fmt.Errorf("sync temp file: %w", err)
		}
	}
	if err = tmp.Close(); err != nil {
		return fmt.Errorf("close temp file: %w", err)
	}
	if err = ops.chmod(tmpName, perm); err != nil {
		if !ops.bestEffortPerm || !isIgnorableChmodErr(err) {
			return fmt.Errorf("chmod temp file: %w", err)
		}
	}
	if err = os.Rename(tmpName, path); err != nil {
		return fmt.Errorf("commit atomic file: %w", err)
	}
	renamed = true
	if durable {
		syncDir(dir)
	}
	return nil
}

func writeFileData(fp *os.File, data []byte) error {
	if _, err := fp.Write(data); err != nil {
		return fmt.Errorf("write temp file: %w", err)
	}
	return nil
}

// syncDir 持久化目录项，使 rename 结果落盘；失败不影响写入结果。
func syncDir(dir string) {
	d, err := os.Open(dir)
	if err != nil {
		return
	}
	defer func() { _ = d.Close() }()
	_ = d.Sync()
}
