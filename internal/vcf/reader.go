// Package vcf provides utilities for reading Variant Call Format (VCF) files,
// including support for compressed (.vcf.gz) files.
//
// It handles header parsing, variant iteration, and format validation.
package vcf

import (
	"bufio"
	"compress/gzip"
	"fmt"
	"io"
	"os"
	"strings"
)

// Reader reads VCF records from input.
type Reader struct {
	file    *os.File
	reader  io.Reader
	gz      *gzip.Reader
	scanner *bufio.Scanner
}

// Open opens a VCF file (plain text or .gz).
//
// Automatically detects compression by file extension (.gz).
// Returns a new Reader or an error if the file cannot be opened.
func Open(path string) (*Reader, error) {
	f, err := os.Open(path)
	if err != nil {
		return nil, fmt.Errorf("open: %w", err)
	}

	r := &Reader{
		file: f,
	}

	var reader io.Reader = f
	if strings.HasSuffix(strings.ToLower(path), ".gz") {
		gz, err := gzip.NewReader(f)
		if err != nil {
			f.Close()
			return nil, fmt.Errorf("open gzip: %w", err)
		}
		reader = gz
		r.gz = gz
	}

	r.reader = reader
	r.scanner = bufio.NewScanner(reader)

	return r, nil
}

// Close closes the underlying file.
//
// If the file was compressed, also closes the gzip reader.
func (r *Reader) Close() error {
	if r.gz != nil {
		if err := r.gz.Close(); err != nil {
			r.file.Close() // still close the file even if gzip close fails
			return fmt.Errorf("close gzip: %w", err)
		}
	}

	if err := r.file.Close(); err != nil {
		return fmt.Errorf("close file: %w", err)
	}

	return nil
}

// ReadHeader reads all meta lines (start with ##...)
// and returns them along with the title line (#CHROM ...)
//
// Returns:
//   - headers: slice of header lines (without #CHROM)
//   - title: fields of $CHROM line
//   - error if any
func (r *Reader) ReadHeader() ([]string, []string, error) {
	var headers []string

	for r.scanner.Scan() {
		line := strings.TrimSpace(r.scanner.Text())
		if strings.HasPrefix(line, "#CHROM") {
			fields := strings.Split(line, "\t")
			return headers, fields, nil
		}
		headers = append(headers, line)
	}

	if err := r.scanner.Err(); err != nil {
		return nil, nil, fmt.Errorf("read header: %w", err)
	}
	return nil, nil, fmt.Errorf("missing #CHROM line")
}

// Each calls the provided function for each variant line.
//
// Stops early if fn returns an error.
// Useful for streaming large VCFs without loading into memory.
func (r *Reader) Each(fn func(fields []string) error) error {
	for r.scanner.Scan() {
		line := strings.TrimSpace(r.scanner.Text())
		if strings.HasPrefix(line, "#") {
			continue
		}
		fields := strings.Split(line, "\t")
		if len(fields) < 9 {
			continue
		}
		if err := fn(fields); err != nil {
			return err
		}
	}
	return r.scanner.Err()
}
