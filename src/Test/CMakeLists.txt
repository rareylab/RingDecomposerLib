add_executable(Test Test.c TestDemo.c TestValidate.c)
set_property(TARGET Test PROPERTY C_STANDARD 90)
target_link_libraries(Test RingDecomposerLib)

# stress test with the complete graph K_n (see TestCompleteGraph.c)
add_executable(TestCompleteGraph TestCompleteGraph.c)
set_property(TARGET TestCompleteGraph PROPERTY C_STANDARD 90)
target_link_libraries(TestCompleteGraph RingDecomposerLib)
