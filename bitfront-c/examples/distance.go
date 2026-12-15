package main

// #cgo pkg-config: bitfront
// #include <bitfront.h>
import "C"

import (
	"fmt"
	"log"
	"unsafe"
)

func view(b []byte) C.bitfront_bytes {
	return C.bitfront_bytes{data: (*C.uint8_t)(unsafe.Pointer(unsafe.SliceData(b))), len: C.size_t(len(b))}
}

func main() {
	var score C.uint64_t
	q, t := []byte("AC\x00GT"), []byte("AC\x00T")
	s := C.bitfront_score(view(q), view(t), nil, &score)
	if s != C.BITFRONT_OK {
		log.Fatal(C.GoString(C.bitfront_status_message(s)))
	}
	fmt.Println(score)
}
