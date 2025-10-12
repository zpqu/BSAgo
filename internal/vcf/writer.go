// Package vcf provides utilities for reading and writing VCF files,
// including support for compressed (.vcf.gz) output.
//
// The Writer type handles header and record serialisation, which automatic 
// gzip compression when the output path ends in ".gz"
package vcf

import (
    "bufio"
    "compress/gzip"
    "fmt"
    "io"
    "os"
    "strings"
)

// Writer writes VCF records to an output file.
type Writer struct {
    file *os.File  // underlying file handle
    writer io.WriteCloser  // writer (plain or gzip)
    buf *bufio.Writer  // buffered writer for performance
}

// Create opens a new VCF file for writing.
func Create(path string) (*Writer, error) {
    f, err := os.Create(path)
    if err != nil {
        return nil, fmt.Errorf("create: %w", err)
    }

    var writer io.WriteCloser

    if strings.HasSuffix(strings.ToLower(path), ".gz") {
        writer = gzip.NewWriter(f)
    } else {
        writer = f
    }

    buf := bufio.NewWriter(writer)
    return &Writer {
        file: f,
        writer: writer,
        buf: buf,
    }, nil
}

// Close flushes any buffered data and closes the underlying writer and file.
func (w *Writer) Close() error {
    // Flush buffer first
    if err := w.buf.Flush(); err != nil {
        return fmt.Errorf("flush: %w", err)
    }

    // Close the writer (gzip.Writer or file)
    if err := w.writer.Close(); err != nil {
        return fmt.Errorf("writer close: %w", err)

    }

    // Close the file only if writer != file
    if w.writer != w.file {
        if err := w.file.Close(); err != nil {
            return fmt.Errorf("file close: %w", err)
        }
    }

    return nil
}

// WriteHeader writes VCF meta header and the #CHROM title line.
func (w *Writer) WriteHeader (headers []string, title []string) error {
    for _, h := range headers {
        if _, err := fmt.Fprintln(w.buf, h); err != nil {
            return fmt.Errorf("write header: %w", err)
        }
    }

    if _, err := fmt.Fprintln(w.buf, strings.Join(title, "\t")); err != nil {
        return fmt.Errorf("write title: %w", err)
    }
    return nil
}

// WriteRecord writes a single variant to the VCF.
func (w *Writer) WriteRecord (fields []string) error {
    if _, err := fmt.Fprintln(w.buf, strings.Join(fields, "\t")); err != nil {
        return fmt.Errorf("write record: %w", err)
    }
    return nil
}

