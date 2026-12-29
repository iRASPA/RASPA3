# Converts a binary weight file into a C translation unit defining an external byte array.
file(SIZE "${INPUT}" total_size)
set(offset 0)
set(chunk 32768)
file(WRITE "${OUTPUT}"
     "#include <stddef.h>\n"
     "extern const unsigned char ${SYMBOL}[];\n"
     "extern const size_t ${SYMBOL}_size;\n"
     "const unsigned char ${SYMBOL}[] = {\n")
while(offset LESS total_size)
  file(READ "${INPUT}" hex_data OFFSET ${offset} LIMIT ${chunk} HEX)
  string(REGEX REPLACE "([0-9a-f][0-9a-f])" "0x\\1," c_bytes "${hex_data}")
  file(APPEND "${OUTPUT}" "${c_bytes}\n")
  math(EXPR offset "${offset} + ${chunk}")
endwhile()
file(APPEND "${OUTPUT}" "0x00};\nconst size_t ${SYMBOL}_size = ${total_size}u;\n")
