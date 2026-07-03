vim.opt.makeprg = "gcc nob.c -o nob.a && ./nob.a build"

vim.api.nvim_create_user_command("Errors",
function()
    local qf = vim.fn.getqflist()
    local errors = {}

    for _, item in ipairs(qf) do
        if item.text and item.text:lower():match("error") then
            table.insert(errors, item)
        end
    end

    vim.fn.setqflist(errors, "r")
end,{})
