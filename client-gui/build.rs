fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut ui = slint_build::CompilerConfiguration::new().with_style("fluent".into());
    if std::env::var("PROFILE").as_deref() == Ok("debug") {
        ui = ui.with_debug_info(true);
    }
    slint_build::compile_with_config("ui/client.slint", ui)?;
    if std::env::var("CARGO_CFG_TARGET_OS").as_deref() == Ok("windows") {
        winresource::WindowsResource::new()
            .set_icon("assets/solid.ico")
            .set("ProductName", "kira-bt distributed client")
            .set("FileDescription", "kira-bt distributed client")
            .compile()?;
    }
    Ok(())
}
